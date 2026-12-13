use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{Read, BufRead, BufReader};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail, ensure};
use indicatif::{ProgressBar, ProgressStyle};
use rusqlite::{Connection, OpenFlags, OptionalExtension, params};
use serde::Deserialize;
use sha2::{Digest, Sha256};
use spectral_matcher::{ComputeParams, LibrarySearchParams, MissingPrecursorMz, ParseConfig, SearchRequest, SearchTaxonomyRequest, SimilarityMetric, run_search_request};

// Bump when the persisted search artifact changes so earlier hits remain historical.
const MATCHER_ARTIFACT_VERSION: &str = "spectral-matcher/0.1.0+lotus-evidence/1";

const SCHEMA: &str = r#"
CREATE TABLE IF NOT EXISTS annotation_runs (
    id INTEGER PRIMARY KEY,
    dataset_id INTEGER NOT NULL,
    filename TEXT NOT NULL,
    ms2_path TEXT,
    ms2_sha256 TEXT,
    registered_ms2_sha256 TEXT,
    library_path TEXT NOT NULL,
    library_sha256 TEXT NOT NULL,
    lotus_csv_path TEXT NOT NULL,
    lotus_csv_sha256 TEXT NOT NULL,
    config_path TEXT NOT NULL,
    config_sha256 TEXT NOT NULL,
    matcher_version TEXT NOT NULL,
    taxon_name TEXT,
    taxon_qid TEXT,
    taxonomy_query TEXT,
    status TEXT NOT NULL CHECK (status IN ('hits','no_hits','error')),
    error TEXT,
    query_count INTEGER NOT NULL DEFAULT 0,
    hit_count INTEGER NOT NULL DEFAULT 0,
    created_at TEXT NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ','now'))
);
CREATE INDEX IF NOT EXISTS idx_annotation_file ON annotation_runs(dataset_id,filename,id DESC);
CREATE TABLE IF NOT EXISTS annotation_features (
    run_id INTEGER NOT NULL REFERENCES annotation_runs(id) ON DELETE CASCADE,
    feature_id TEXT NOT NULL,
    precursor_mz REAL NOT NULL,
    hit_count INTEGER NOT NULL,
    status TEXT NOT NULL CHECK (status IN ('hits','no_hits')),
    PRIMARY KEY(run_id,feature_id)
);
CREATE TABLE IF NOT EXISTS annotation_hits (
    run_id INTEGER NOT NULL REFERENCES annotation_runs(id) ON DELETE CASCADE,
    feature_id TEXT NOT NULL,
    rank INTEGER NOT NULL,
    rank_before_taxonomy INTEGER,
    library_spectrum_id TEXT NOT NULL,
    library_name TEXT NOT NULL,
    library_inchikey TEXT,
    library_headers_json TEXT NOT NULL,
    spectral_score REAL NOT NULL,
    taxonomic_score REAL NOT NULL,
    combined_score REAL NOT NULL,
    taxonomic_support TEXT NOT NULL CHECK (taxonomic_support IN ('supported','unsupported')),
    matches INTEGER NOT NULL,
    ms1_deviation_ppm REAL NOT NULL,
    matched_organism_name TEXT,
    matched_organism_wikidata TEXT,
    matched_shared_rank TEXT,
    matched_short_inchikey TEXT,
    matched_lotus_inchikey TEXT,
    matched_lotus_structure_wikidata TEXT,
    matched_lotus_reference_wikidata TEXT,
    matched_lotus_reference_doi TEXT,
    PRIMARY KEY(run_id,feature_id,rank)
);
CREATE VIEW IF NOT EXISTS annotation_run_status AS
SELECT r.*, (p.ms2_sha256 IS NOT NULL AND r.ms2_sha256 = p.ms2_sha256
    AND r.registered_ms2_sha256 = p.ms2_sha256) AS is_current
FROM annotation_runs r LEFT JOIN processed_spectra p
ON p.dataset_id=r.dataset_id AND p.filename=r.filename;
CREATE VIEW IF NOT EXISTS annotation_current_runs AS
SELECT * FROM (
    SELECT s.*, row_number() OVER (PARTITION BY dataset_id,filename ORDER BY id DESC) AS latest_rank
    FROM annotation_run_status s WHERE is_current=1
) WHERE latest_rank=1;
"#;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Settings {
    library_polarity: String,
    parse: ParseSettings,
    search: SearchSettings,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ParseSettings {
    query_identifier: String,
    library_identifier: String,
    min_peaks: usize,
    max_peaks: usize,
    missing_precursor_mz: MissingPrecursorMz,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SearchSettings {
    metric: SimilarityMetric,
    precursor_mz_tolerance: f64,
    fragment_mz_tolerance: f64,
    mz_power: f64,
    intensity_power: f64,
    top_n_peaks: usize,
    min_matched_peaks: usize,
    min_similarity_threshold: f64,
    top_n: usize,
}

impl Settings {
    fn parse(&self) -> ParseConfig {
        ParseConfig {
            identifier: self.parse.query_identifier.clone(),
            query_identifier: Some(self.parse.query_identifier.clone()),
            library_identifier: Some(self.parse.library_identifier.clone()),
            min_peaks: self.parse.min_peaks,
            max_peaks: self.parse.max_peaks,
            missing_precursor_mz: self.parse.missing_precursor_mz,
        }
    }

    fn search(&self) -> LibrarySearchParams {
        let s = &self.search;
        LibrarySearchParams {
            compute: ComputeParams {
                metric: s.metric,
                fragment_mz_tolerance: s.fragment_mz_tolerance,
                mz_power: s.mz_power,
                intensity_power: s.intensity_power,
                top_n_peaks: Some(s.top_n_peaks),
            },
            precursor_mz_tolerance: s.precursor_mz_tolerance,
            min_matched_peaks: s.min_matched_peaks,
            min_similarity_threshold: s.min_similarity_threshold,
            top_n: s.top_n,
        }
    }

    fn validate(&self) -> Result<()> {
        ensure!(self.library_polarity == "positive", "library_polarity must explicitly be 'positive'; negative-mode matching is unsupported");
        ensure!(self.parse.query_identifier == "FEATURE_ID", "query_identifier must be FEATURE_ID for picoto MS2 spectra");
        ensure!(!self.parse.library_identifier.trim().is_empty(), "library_identifier must not be empty");
        ensure!(self.parse.min_peaks > 0 && self.parse.max_peaks >= self.parse.min_peaks, "invalid parse peak limits");
        let s = &self.search;
        ensure!(s.top_n > 0 && s.top_n_peaks > 0 && s.min_matched_peaks > 0, "search top_n, top_n_peaks and min_matched_peaks must be positive");
        ensure!(s.precursor_mz_tolerance.is_finite() && s.precursor_mz_tolerance > 0.0, "precursor_mz_tolerance must be positive and finite");
        ensure!(s.fragment_mz_tolerance.is_finite() && s.fragment_mz_tolerance > 0.0, "fragment_mz_tolerance must be positive and finite");
        ensure!(s.mz_power.is_finite() && s.intensity_power.is_finite(), "peak powers must be finite");
        ensure!(s.min_similarity_threshold.is_finite() && (0.0..=1.0).contains(&s.min_similarity_threshold), "min_similarity_threshold must be in [0,1]");
        Ok(())
    }
}

#[derive(Debug)]
struct FileRow {
    dataset_id: i64,
    filename: String,
    column_name: String,
    sample_type: Option<String>,
    ionization_mode_present: bool,
    ionization_mode: Option<String>,
    taxon_name: Option<String>,
    taxon_qid: Option<String>,
    taxon_error: Option<String>,
    ms2_path: Option<String>,
    ms2_sha256: Option<String>,
}

struct Reference {
    path: PathBuf,
    hash: String,
}

fn sha256(path: &Path) -> Result<String> {
    let mut input = BufReader::new(File::open(path).with_context(|| format!("opening {}", path.display()))?);
    let mut digest = Sha256::new();
    let mut buffer = [0u8; 64 * 1024];
    loop {
        let count = input.read(&mut buffer)?;
        if count == 0 { break; }
        digest.update(&buffer[..count]);
    }
    Ok(format!("{:x}", digest.finalize()))
}

fn reference(path: &Path) -> Result<Reference> {
    let canonical = path.canonicalize().with_context(|| format!("resolving {}", path.display()))?;
    ensure!(canonical.is_file(), "{} must be a file", canonical.display());
    let hash = sha256(&canonical)?;
    Ok(Reference { path: canonical, hash })
}

fn path_text(path: &Path) -> Result<&str> { path.to_str().context("non-UTF-8 path") }

fn rows(db: &Connection) -> Result<Vec<FileRow>> {
    let mut query = db.prepare("SELECT f.dataset_id, f.filename, f.column_name,
        json_extract(s.attributes_json,'$.sample_type'),
        json_type(s.attributes_json,'$.ionization_mode') IS NOT NULL,
        CAST(json_extract(s.attributes_json,'$.ionization_mode') AS TEXT),
        t.name, r.qid, r.error, p.ms2_path, p.ms2_sha256
        FROM spectrum_files f
        JOIN datasets d ON d.id=f.dataset_id
        JOIN sample_rows s ON s.dataset_id=f.dataset_id AND s.row_number=f.row_number
        LEFT JOIN taxa t ON t.id=s.taxon_id
        LEFT JOIN taxon_resolutions r ON r.taxon_id=t.id
        LEFT JOIN processed_spectra p ON p.dataset_id=f.dataset_id AND p.filename=f.filename
        ORDER BY f.dataset_id, f.filename")?;
    let mapped = query.query_map([], |r| Ok(FileRow {
        dataset_id: r.get(0)?, filename: r.get(1)?, column_name: r.get(2)?,
        sample_type: r.get(3)?, ionization_mode_present: r.get(4)?, ionization_mode: r.get(5)?,
        taxon_name: r.get(6)?, taxon_qid: r.get(7)?,
        taxon_error: r.get(8)?, ms2_path: r.get(9)?, ms2_sha256: r.get(10)?,
    }))?;
    let files = mapped.collect::<rusqlite::Result<Vec<_>>>()?;
    Ok(files)
}

fn inspect_query(path: &Path) -> Result<()> {
    let mut reader = BufReader::new(File::open(path)?);
    let mut line = String::new();
    let mut ids = HashSet::new();
    let mut in_block = false;
    let mut id = None;
    let mut positive_charge = false;
    let mut blocks = 0;
    while reader.read_line(&mut line)? != 0 {
        let entry = line.trim();
        if entry.eq_ignore_ascii_case("BEGIN IONS") {
            ensure!(!in_block, "nested BEGIN IONS");
            in_block = true;
            id = None;
            positive_charge = false;
        } else if entry.eq_ignore_ascii_case("END IONS") {
            ensure!(in_block, "END IONS outside spectrum");
            ensure!(positive_charge, "MGF spectrum missing explicit positive CHARGE");
            let id = id.take().context("MGF spectrum missing FEATURE_ID")?;
            ensure!(ids.insert(id), "duplicate FEATURE_ID in query MGF");
            blocks += 1;
            in_block = false;
        } else if in_block {
            if let Some(value) = entry.strip_prefix("FEATURE_ID=") {
                ensure!(id.replace(value.trim().to_owned()).is_none() && !value.trim().is_empty(), "duplicate or empty FEATURE_ID header");
            }
            if let Some(value) = entry.strip_prefix("CHARGE=") {
                ensure!(!value.trim().ends_with('-'), "negative polarity query MGF is unsupported");
                ensure!(value.trim().ends_with('+'), "MGF spectrum has unknown polarity");
                positive_charge = true;
            }
        }
        line.clear();
    }
    ensure!(!in_block && blocks > 0, "MGF has no complete MS2 spectra");
    Ok(())
}

fn record(db: &mut Connection, file: &FileRow, library: &Reference, lotus: &Reference, config: &Reference,
    actual_path: Option<&Path>, actual_hash: Option<&str>, taxon: Option<&str>,
    result: Result<spectral_matcher::SearchArtifact>) -> Result<(String, usize, usize)> {
    let tx = db.transaction()?;
    let (status, error, query_count, hit_count) = match &result {
        Ok(artifact) => {
            ensure!(artifact.result.taxonomic_reranking_applied, "matcher did not apply taxonomy");
            let count = artifact.result.hits.len();
            (if count == 0 { "no_hits" } else { "hits" }, None, artifact.result.query_count, count)
        }
        Err(error) => ("error", Some(format!("{error:#}")), 0, 0),
    };
    tx.execute("INSERT INTO annotation_runs(dataset_id,filename,ms2_path,ms2_sha256,registered_ms2_sha256,
        library_path,library_sha256,lotus_csv_path,lotus_csv_sha256,config_path,config_sha256,matcher_version,
        taxon_name,taxon_qid,taxonomy_query,status,error,query_count,hit_count)
        VALUES(?1,?2,?3,?4,?5,?6,?7,?8,?9,?10,?11,?12,?13,?14,?15,?16,?17,?18,?19)", params![
            file.dataset_id, file.filename, actual_path.map(path_text).transpose()?, actual_hash,
            file.ms2_sha256, path_text(&library.path)?, library.hash, path_text(&lotus.path)?, lotus.hash,
            path_text(&config.path)?, config.hash, MATCHER_ARTIFACT_VERSION, file.taxon_name,
            file.taxon_qid, taxon, status, error, query_count as i64, hit_count as i64
        ])?;
    let run_id = tx.last_insert_rowid();
    if let Ok(artifact) = &result {
        let mut counts = vec![0usize; artifact.query_spectra.len()];
        for hit in &artifact.result.hits {
            let count = counts.get_mut(hit.query_index).context("matcher query index out of range")?;
            *count += 1;
        }
        for (query, count) in artifact.query_spectra.iter().zip(counts) {
            let feature = query.feature_id.as_deref().context("matcher omitted FEATURE_ID")?;
            tx.execute("INSERT INTO annotation_features(run_id,feature_id,precursor_mz,hit_count,status) VALUES(?1,?2,?3,?4,?5)", params![
                run_id, feature, query.precursor_mz, count as i64, if count == 0 { "no_hits" } else { "hits" }
            ])?;
        }
    }
    if let Ok(artifact) = result {
        for hit in &artifact.result.hits {
            let query = artifact.query_spectra.get(hit.query_index).context("matcher query index out of range")?;
            let feature = query.feature_id.as_deref().context("matcher omitted FEATURE_ID")?;
            let lib = artifact.library_spectra.get(hit.library_index).context("matcher library index out of range")?;
            tx.execute("INSERT INTO annotation_hits(run_id,feature_id,rank,rank_before_taxonomy,library_spectrum_id,library_name,
                library_inchikey,library_headers_json,spectral_score,taxonomic_score,combined_score,taxonomic_support,matches,
                ms1_deviation_ppm,matched_organism_name,matched_organism_wikidata,matched_shared_rank,matched_short_inchikey,
                matched_lotus_inchikey,matched_lotus_structure_wikidata,matched_lotus_reference_wikidata,matched_lotus_reference_doi)
                VALUES(?1,?2,?3,?4,?5,?6,?7,?8,?9,?10,?11,?12,?13,?14,?15,?16,?17,?18,?19,?20,?21,?22)", params![
                run_id, feature, hit.rank as i64, hit.rank_before_taxonomy.map(|n| n as i64),
                lib.spectrum_id, lib.raw_name, lib.headers.get("INCHIKEY"), serde_json::to_string(&lib.headers)?,
                hit.spectral_score, hit.taxonomic_score, hit.combined_score,
                if hit.taxonomic_score > 0.0 { "supported" } else { "unsupported" }, hit.matches as i64,
                hit.ms1_deviation_ppm, hit.matched_organism_name, hit.matched_organism_wikidata,
                hit.matched_shared_rank, hit.matched_short_inchikey, hit.matched_lotus_inchikey,
                hit.matched_lotus_structure_wikidata, hit.matched_lotus_reference_wikidata,
                hit.matched_lotus_reference_doi
            ])?;
        }
    }
    tx.commit()?;
    Ok((status.to_owned(), query_count, hit_count))
}

fn search_file(file: &FileRow, input: &Path, label: &str, settings: &Settings,
    library: &Reference, lotus: &Reference) -> (Option<String>, Result<spectral_matcher::SearchArtifact>) {
    let mut taxon_query = None;
    let outcome = (|| -> Result<spectral_matcher::SearchArtifact> {
        inspect_query(input)?;
        let name = file.taxon_name.as_deref().context("sample has no linked taxon")?;
        let qid = file.taxon_qid.as_deref().context("sample taxon has no successful cunaguaro resolution")?;
        taxon_query = Some(name.to_owned());
        let request = SearchRequest {
            query_source_label: label.to_owned(), query_mgf_text: None,
            query_mgf_path: Some(path_text(input)?.to_owned()),
            library_source_label: path_text(&library.path)?.to_owned(), library_mgf_text: None,
            library_mgf_path: Some(path_text(&library.path)?.to_owned()),
            parse: settings.parse(), search: settings.search(),
            taxonomy: Some(SearchTaxonomyRequest {
                query_text: name.to_owned(), lotus_source_label: path_text(&lotus.path)?.to_owned(),
                lotus_csv_text: None, lotus_csv_path: Some(path_text(&lotus.path)?.to_owned()),
                feature_sources: None,
            }), query_key: None,
        };
        let artifact = match run_search_request(request.clone()) {
            Ok(artifact) => artifact,
            Err(error) if error.contains("Biosource not found in LOTUS") => {
                taxon_query = Some(qid.to_owned());
                let mut fallback = request;
                fallback.taxonomy.as_mut().context("taxonomy missing")?.query_text = qid.to_owned();
                run_search_request(fallback).map_err(|err| anyhow::anyhow!("resolved taxon {name} ({qid}) not found in LOTUS CSV: {err}"))?
            }
            Err(error) => bail!("{error}"),
        };
        ensure!(artifact.query_stats.accepted > 0, "matcher accepted no query MS2 spectra: {:?}", artifact.query_stats);
        ensure!(artifact.library_stats.accepted > 0, "matcher accepted no positive-mode library spectra: {:?}", artifact.library_stats);
        Ok(artifact)
    })();
    (taxon_query, outcome)
}

fn annotate(db_path: &Path, library_path: &Path, lotus_path: &Path, config_path: &Path, verbose: bool) -> Result<usize> {
    ensure!(db_path.is_file(), "peregrino database does not exist: {}", db_path.display());
    let db_path = db_path.canonicalize()?;
    let config = reference(config_path)?;
    let settings: Settings = toml::from_str(&fs::read_to_string(&config.path).context("reading config")?).context("parsing config")?;
    settings.validate()?;
    eprintln!("hashing positive-mode library and LOTUS CSV...");
    let library = reference(library_path)?;
    let lotus = reference(lotus_path)?;
    let mut db = Connection::open_with_flags(&db_path, OpenFlags::SQLITE_OPEN_READ_WRITE)
        .with_context(|| format!("opening existing peregrino database {}", db_path.display()))?;
    db.pragma_update(None, "foreign_keys", "ON")?;
    let files = rows(&db).context("reading peregrino metadata (run registration and cunaguaro first)")?;
    db.execute_batch(SCHEMA)?;
    let has_taxonomy_query: i64 = db.query_row(
        "SELECT count(*) FROM pragma_table_info('annotation_runs') WHERE name='taxonomy_query'",
        [],
        |row| row.get(0),
    )?;
    if has_taxonomy_query == 0 {
        let migration = db.transaction()?;
        migration.execute_batch("ALTER TABLE annotation_runs ADD COLUMN taxonomy_query TEXT;
            UPDATE annotation_runs SET taxonomy_query = taxon_qid,
                taxon_qid = (SELECT r.qid FROM taxa t JOIN taxon_resolutions r ON r.taxon_id=t.id
                    WHERE t.name=annotation_runs.taxon_name LIMIT 1);")?;
        migration.commit()?;
    }
    let migration = db.transaction()?;
    for column in [
        "matched_lotus_inchikey",
        "matched_lotus_structure_wikidata",
        "matched_lotus_reference_wikidata",
        "matched_lotus_reference_doi",
    ] {
        let exists: bool = migration.query_row(
            "SELECT EXISTS(SELECT 1 FROM pragma_table_info('annotation_hits') WHERE name=?1)",
            [column],
            |row| row.get(0),
        )?;
        if !exists {
            migration.execute_batch(&format!("ALTER TABLE annotation_hits ADD COLUMN {column} TEXT;"))?;
        }
    }
    migration.commit()?;
    let mut viable = 0usize;
    let mut skipped = 0usize;
    let mut hits = 0usize;
    let mut no_hits = 0usize;
    let mut errors = 0usize;
    let mut reused = 0usize;
    let mut total_hits = 0usize;
    let progress = ProgressBar::new(files.len() as u64);
    progress.set_style(ProgressStyle::with_template(
        "{spinner:.cyan} [{elapsed_precise}] [{bar:40.cyan/blue}] {pos}/{len} files",
    )?);
    progress.enable_steady_tick(std::time::Duration::from_millis(120));
    for (index, file) in files.iter().enumerate() {
        let label = format!("{}:{}", file.dataset_id, file.filename);
        let sample_type = file.sample_type.as_deref().unwrap_or("").to_ascii_lowercase();
        if sample_type.contains("qc") || sample_type.contains("blank") || sample_type.contains("quality control") {
            skipped += 1;
            if verbose { eprintln!("[{}/{}] {label}: skip sample_type={sample_type}", index+1, files.len()); }
            progress.inc(1);
            continue;
        }
        let mode = file.ionization_mode.as_deref().map(str::trim);
        let explicit = file.ionization_mode_present;
        let negative = if explicit {
            mode.is_some_and(|value| value.eq_ignore_ascii_case("negative"))
        } else {
            let column = file.column_name.to_ascii_lowercase();
            column.contains("negative") || column.contains("_neg")
        };
        if negative {
            skipped += 1;
            if verbose { eprintln!("[{}/{}] {label}: skip negative polarity (unsupported)", index+1, files.len()); }
            progress.inc(1);
            continue;
        }

        let mut actual_path = None;
        let mut actual_hash = None;
        let prepared = (|| -> Result<()> {
            if explicit {
                ensure!(mode.is_some_and(|value| value.eq_ignore_ascii_case("positive")),
                    "unsupported ionization_mode in metadata: {}",
                    file.ionization_mode.as_deref().unwrap_or("null"));
            }
            let registered = file.ms2_path.as_deref().context("no registered picoto MS2 MGF in processed_spectra")?;
            let registered_hash = file.ms2_sha256.as_deref().context("missing registered MS2 hash")?;
            let input = reference(Path::new(registered)).context("registered MS2 MGF missing/unreadable")?;
            actual_path = Some(input.path);
            actual_hash = Some(input.hash);
            ensure!(actual_hash.as_deref() == Some(registered_hash), "registered MS2 SHA-256 differs from current file; re-register picoto output");
            let name = file.taxon_name.as_deref().context("sample has no linked taxon")?;
            ensure!(file.taxon_error.is_none(), "taxon resolution failed for {name}: {}", file.taxon_error.as_deref().unwrap_or(""));
            file.taxon_qid.as_deref().context("sample taxon has no successful cunaguaro resolution")?;
            Ok(())
        })();
        if prepared.is_ok() {
            let last: Option<(String, i64, i64)> = db.query_row(
                "SELECT status,query_count,hit_count FROM annotation_runs
                 WHERE dataset_id=?1 AND filename=?2 AND ms2_sha256=?3 AND registered_ms2_sha256=?3
                   AND library_sha256=?4 AND lotus_csv_sha256=?5 AND config_sha256=?6
                   AND taxon_name=?7 AND taxon_qid=?8 AND matcher_version=?9
                 ORDER BY id DESC LIMIT 1",
                params![file.dataset_id, file.filename, actual_hash.as_deref(), library.hash,
                    lotus.hash, config.hash, file.taxon_name, file.taxon_qid, MATCHER_ARTIFACT_VERSION],
                |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?)),
            ).optional()?;
            if let Some((status, queries, count)) = last
                && (status == "hits" || status == "no_hits")
            {
                viable += 1;
                reused += 1;
                if status == "hits" { hits += 1; } else { no_hits += 1; }
                total_hits += count as usize;
                eprintln!("[{}/{}] {label}: reused {status} queries={queries} hits={count}", index+1, files.len());
                progress.inc(1);
                continue;
            }
        }

        if file.ms2_path.is_some() { viable += 1; }
        eprintln!("[{}/{}] {label}: searching", index+1, files.len());
        let (taxon_query, outcome) = match prepared {
            Ok(()) => search_file(file, actual_path.as_deref().context("missing prepared MS2 path")?,
                &label, &settings, &library, &lotus),
            Err(error) => (None, Err(error)),
        };
        let (status, queries, count) = record(&mut db, file, &library, &lotus, &config,
            actual_path.as_deref(), actual_hash.as_deref(), taxon_query.as_deref(), outcome)?;
        total_hits += count;
        match status.as_str() {
            "hits" => hits += 1,
            "no_hits" => no_hits += 1,
            _ => errors += 1,
        }
        if status == "error" {
            let message: String = db.query_row("SELECT error FROM annotation_runs WHERE id=last_insert_rowid()", [], |r| r.get(0))?;
            eprintln!("[{}/{}] {label}: ERROR {message}", index+1, files.len());
        } else {
            eprintln!("[{}/{}] {label}: {status} queries={queries} hits={count}", index+1, files.len());
        }
        progress.inc(1);
    }
    progress.finish_and_clear();
    println!("files={} viable={viable} skipped={skipped} reused={reused} hit_files={hits} no_hit_files={no_hits} total_hits={total_hits} errors={errors}", files.len());
    ensure!(viable > 0, "zero viable files: register at least one positive-mode biological picoto MS2 MGF");
    Ok(errors)
}

fn main() {
    match execute() {
        Ok(0) => {}
        Ok(errors) => {
            eprintln!("hocofaisan: {errors} file(s) failed; inspect annotation_runs.error");
            std::process::exit(2); // Completed traversal; per-file errors are persisted for retry.
        }
        Err(error) => {
            eprintln!("hocofaisan: {error:#}");
            std::process::exit(1);
        }
    }
}

fn execute() -> Result<usize> {
    let mut args = std::env::args().skip(1);
    ensure!(args.next().as_deref() == Some("annotate"), "usage: hocofaisan annotate --db PATH --library PATH --lotus-csv PATH --config PATH [--verbose]");
    let mut db = None;
    let mut library = None;
    let mut lotus = None;
    let mut config = None;
    let mut verbose = false;
    while let Some(flag) = args.next() {
        let target = match flag.as_str() {
            "--db" => &mut db,
            "--library" => &mut library,
            "--lotus-csv" => &mut lotus,
            "--config" => &mut config,
            "--verbose" => { verbose = true; continue; }
            _ => bail!("unknown option {flag}"),
        };
        ensure!(target.is_none(), "duplicate option {flag}");
        *target = Some(PathBuf::from(args.next().with_context(|| format!("{flag} requires a path"))?));
    }
    annotate(&db.context("--db required")?, &library.context("--library required")?,
        &lotus.context("--lotus-csv required")?, &config.context("--config required")?, verbose)
}
