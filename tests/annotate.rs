use std::{fs, path::Path, process::Command};

use rusqlite::{Connection, params};
use sha2::{Digest, Sha256};

const CONFIG: &str = "library_polarity = 'positive'\n[parse]\nquery_identifier = 'FEATURE_ID'\nlibrary_identifier = 'INCHIKEY'\nmin_peaks = 2\nmax_peaks = 100\nmissing_precursor_mz = 'reject'\n[search]\nmetric = 'HungarianCosine'\nprecursor_mz_tolerance = 0.02\nfragment_mz_tolerance = 0.02\nmz_power = 0.0\nintensity_power = 1.0\ntop_n_peaks = 10\nmin_matched_peaks = 2\nmin_similarity_threshold = 0.1\ntop_n = 3\n";
const LOTUS: &str = "structure_inchikey,organism_wikidata,organism_name,organism_taxonomy_01domain,organism_taxonomy_02kingdom,organism_taxonomy_03phylum,organism_taxonomy_04class,organism_taxonomy_05order,organism_taxonomy_06family,organism_taxonomy_07tribe,organism_taxonomy_08genus,organism_taxonomy_09species,organism_taxonomy_10varietas,structure_wikidata,reference_wikidata,reference_doi\nUZLXIIADBIXQHY-JNUSPZCGSA-N,http://www.wikidata.org/entity/Q1,Datura stramonium,Eukaryota,Archaeplastida,Streptophyta,Magnoliopsida,Solanales,Solanaceae,NA,Datura,Datura stramonium,NA,http://www.wikidata.org/entity/Q105282296,http://www.wikidata.org/entity/Q105282295,10.1007/BF00565881\nBBBBBBBBBBBBBB-222,http://www.wikidata.org/entity/Q2,Panax ginseng,Bacteria,NA,NA,NA,NA,NA,NA,NA,NA,NA,,,\n";
const LIBRARY: &str = "BEGIN IONS\nNAME=Panax\nINCHIKEY=BBBBBBBBBBBBBB-222\nPEPMASS=100\nCHARGE=1+\n10 100\n20 80\nEND IONS\nBEGIN IONS\nNAME=Datura\nINCHIKEY=UZLXIIADBIXQHY-UHFFFAOYSA-N\nPEPMASS=100\nCHARGE=1+\n10 100\n20 80\nEND IONS\n";
const QUERY: &str = "BEGIN IONS\nFEATURE_ID=1\nTITLE=query\nPEPMASS=100\nCHARGE=1+\n10 100\n20 80\nEND IONS\n";

struct Fixture {
    dir: tempfile::TempDir,
    db: std::path::PathBuf,
}

impl Fixture {
    fn new() -> Self {
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path().join("flock.sqlite");
        let conn = Connection::open(&db).unwrap();
        conn.execute_batch(r#"PRAGMA foreign_keys=ON;
            CREATE TABLE datasets(id INTEGER PRIMARY KEY, doi TEXT, root TEXT, metadata_path TEXT, ms_dir TEXT);
            CREATE TABLE taxa(id INTEGER PRIMARY KEY, name TEXT);
            CREATE TABLE taxon_resolutions(taxon_id INTEGER PRIMARY KEY, qid TEXT, catalogue_of_life_id TEXT, error TEXT);
            CREATE TABLE sample_rows(dataset_id INTEGER, row_number INTEGER, sample_id TEXT, taxon_id INTEGER, attributes_json TEXT, PRIMARY KEY(dataset_id,row_number));
            CREATE TABLE spectrum_files(dataset_id INTEGER, filename TEXT, row_number INTEGER, column_name TEXT, relative_path TEXT, PRIMARY KEY(dataset_id,filename));
            CREATE TABLE processed_spectra(dataset_id INTEGER, filename TEXT, ms2_path TEXT NOT NULL, ms2_sha256 TEXT NOT NULL, features_path TEXT NOT NULL, paired_path TEXT, registered_at TEXT, PRIMARY KEY(dataset_id,filename));
            INSERT INTO datasets VALUES(1,'doi','/tmp','/tmp/m','/tmp/s');
            INSERT INTO taxa VALUES(1,'Datura stramonium');
            INSERT INTO taxon_resolutions VALUES(1,'Q1',NULL,NULL);
            INSERT INTO sample_rows VALUES(1,1,'sample',1,'{"sample_type":"sample"}');
            INSERT INTO sample_rows VALUES(1,2,'blank',NULL,'{"sample_type":"blank"}');
            INSERT INTO sample_rows VALUES(1,3,'negative',1,'{"sample_type":"sample"}');
            INSERT INTO spectrum_files VALUES(1,'raw.mzML',1,'positive_filename','raw.mzML');
            INSERT INTO spectrum_files VALUES(1,'blank.mzML',2,'positive_filename','blank.mzML');
            INSERT INTO spectrum_files VALUES(1,'negative.mzML',3,'negative_filename','negative.mzML');"#).unwrap();
        fs::write(dir.path().join("library.mgf"), LIBRARY).unwrap();
        fs::write(dir.path().join("lotus.csv"), LOTUS).unwrap();
        fs::write(dir.path().join("config.toml"), CONFIG).unwrap();
        Self { dir, db }
    }

    fn register(&self, filename: &str, mgf: &str) {
        let path = self.dir.path().join(format!("{filename}.mgf"));
        fs::write(&path, mgf).unwrap();
        let digest = format!("{:x}", Sha256::digest(mgf.as_bytes()));
        Connection::open(&self.db).unwrap().execute("INSERT INTO processed_spectra(dataset_id,filename,ms2_path,ms2_sha256,features_path) VALUES(1,?1,?2,?3,?4) ON CONFLICT(dataset_id,filename) DO UPDATE SET ms2_path=excluded.ms2_path, ms2_sha256=excluded.ms2_sha256", params![filename, path.to_str().unwrap(), digest, path.to_str().unwrap()]).unwrap();
    }

    fn run(&self) -> std::process::Output {
        Command::new(env!("CARGO_BIN_EXE_hocofaisan"))
            .args(["annotate", "--db", self.db.to_str().unwrap(), "--library", self.dir.path().join("library.mgf").to_str().unwrap(), "--lotus-csv", self.dir.path().join("lotus.csv").to_str().unwrap(), "--config", self.dir.path().join("config.toml").to_str().unwrap()])
            .output().unwrap()
    }

    fn connection(&self) -> Connection { Connection::open(&self.db).unwrap() }
}

#[test]
fn taxonomy_reranks_all_hits_and_archives_stale_runs() {
    let f = Fixture::new();
    f.register("raw.mzML", QUERY);
    let output = f.run();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let db = f.connection();
    let hits: Vec<(i64, String, f64, String)> = db.prepare("SELECT rank, library_name, taxonomic_score, taxonomic_support FROM annotation_hits ORDER BY rank").unwrap().query_map([], |r| Ok((r.get(0)?,r.get(1)?,r.get(2)?,r.get(3)?))).unwrap().map(Result::unwrap).collect();
    assert_eq!(hits.len(), 2);
    assert_eq!(hits[0].1, "Datura");
    let (qid, query): (String, String) = db.query_row(
        "SELECT taxon_qid, taxonomy_query FROM annotation_runs WHERE filename='raw.mzML'",
        [],
        |row| Ok((row.get(0)?, row.get(1)?)),
    ).unwrap();
    assert_eq!((qid.as_str(), query.as_str()), ("Q1", "Datura stramonium"));
    assert!(hits[0].2 > 0.0);
    assert_eq!(hits[1].3, "unsupported");
    assert!(String::from_utf8_lossy(&output.stderr).contains("hits=2"));
    f.register("raw.mzML", &QUERY.replace("FEATURE_ID=1", "FEATURE_ID=2"));
    let stale: i64 = db.query_row("SELECT COUNT(*) FROM annotation_run_status WHERE is_current=0", [], |r| r.get(0)).unwrap();
    assert_eq!(stale, 1);
    assert!(f.run().status.success());
    assert_eq!(db.query_row("SELECT COUNT(*) FROM annotation_runs WHERE filename='raw.mzML'", [], |r| r.get::<_, i64>(0)).unwrap(), 2);
}

#[test]
fn selected_lotus_biosource_and_citation_are_distinct_from_library_candidate() {
    let f = Fixture::new();
    f.register("raw.mzML", QUERY);
    let output = f.run();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let db = f.connection();
    let evidence: (String, String, String, String, String) = db.query_row(
        "SELECT library_inchikey,matched_lotus_inchikey,matched_lotus_structure_wikidata,
            matched_lotus_reference_wikidata,matched_lotus_reference_doi
         FROM annotation_hits WHERE library_name='Datura'",
        [],
        |row| Ok((row.get(0)?,row.get(1)?,row.get(2)?,row.get(3)?,row.get(4)?)),
    ).unwrap();
    assert_eq!(evidence, (
        "UZLXIIADBIXQHY-UHFFFAOYSA-N".into(),
        "UZLXIIADBIXQHY-JNUSPZCGSA-N".into(),
        "http://www.wikidata.org/entity/Q105282296".into(),
        "http://www.wikidata.org/entity/Q105282295".into(),
        "10.1007/BF00565881".into(),
    ));
    let unsupported: (Option<String>, Option<String>, Option<String>, Option<String>) = db.query_row(
        "SELECT matched_lotus_inchikey,matched_lotus_structure_wikidata,
            matched_lotus_reference_wikidata,matched_lotus_reference_doi
         FROM annotation_hits WHERE library_name='Panax'",
        [],
        |row| Ok((row.get(0)?,row.get(1)?,row.get(2)?,row.get(3)?)),
    ).unwrap();
    assert_eq!(unsupported, (Some("BBBBBBBBBBBBBB-222".into()), None, None, None));
}

#[test]
fn legacy_annotation_hits_are_migrated_without_invented_evidence_or_cache_reuse() {
    let f = Fixture::new();
    f.register("raw.mzML", QUERY);
    assert!(f.run().status.success());
    let db = f.connection();
    db.execute_batch("ALTER TABLE annotation_hits DROP COLUMN matched_lotus_inchikey;
        ALTER TABLE annotation_hits DROP COLUMN matched_lotus_structure_wikidata;
        ALTER TABLE annotation_hits DROP COLUMN matched_lotus_reference_wikidata;
        ALTER TABLE annotation_hits DROP COLUMN matched_lotus_reference_doi;
        UPDATE annotation_runs SET matcher_version='spectral-matcher/0.1.0';").unwrap();

    let output = f.run();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert!(String::from_utf8_lossy(&output.stdout).contains("reused=0"));
    assert_eq!(db.query_row("SELECT count(*) FROM annotation_runs", [], |row| row.get::<_, i64>(0)).unwrap(), 2);
    let evidence: Vec<(i64, Option<String>, Option<String>, Option<String>, Option<String>)> = db.prepare(
        "SELECT run_id,matched_lotus_inchikey,matched_lotus_structure_wikidata,
            matched_lotus_reference_wikidata,matched_lotus_reference_doi
         FROM annotation_hits WHERE library_name='Datura' ORDER BY run_id",
    ).unwrap().query_map([], |row| Ok((row.get(0)?,row.get(1)?,row.get(2)?,row.get(3)?,row.get(4)?)))
        .unwrap().map(Result::unwrap).collect();
    assert_eq!(evidence.len(), 2);
    assert_eq!(evidence[0].1, None);
    assert_eq!(evidence[0].2, None);
    assert_eq!(evidence[0].3, None);
    assert_eq!(evidence[0].4, None);
    assert_eq!(db.query_row(
        "SELECT count(*) FROM annotation_hits WHERE run_id=?1 AND
            (matched_lotus_inchikey IS NOT NULL OR matched_lotus_structure_wikidata IS NOT NULL
             OR matched_lotus_reference_wikidata IS NOT NULL OR matched_lotus_reference_doi IS NOT NULL)",
        [evidence[0].0],
        |row| row.get::<_, i64>(0),
    ).unwrap(), 0);
    assert_eq!(evidence[1].1.as_deref(), Some("UZLXIIADBIXQHY-JNUSPZCGSA-N"));
    assert_eq!(evidence[1].2.as_deref(), Some("http://www.wikidata.org/entity/Q105282296"));
    assert_eq!(evidence[1].3.as_deref(), Some("http://www.wikidata.org/entity/Q105282295"));
    assert_eq!(evidence[1].4.as_deref(), Some("10.1007/BF00565881"));
    assert_eq!(db.query_row("SELECT id FROM annotation_current_runs", [], |row| row.get::<_, i64>(0)).unwrap(), evidence[1].0);
}

#[test]
fn resolved_qid_finds_taxonomy_when_sample_name_is_absent_from_lotus() {
    let f = Fixture::new();
    f.register("raw.mzML", QUERY);
    let db = f.connection();
    db.execute("UPDATE taxa SET name='Unlisted synonym'", []).unwrap();
    let output = f.run();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let (status, taxonomy_query): (String, String) = db.query_row(
        "SELECT status,taxonomy_query FROM annotation_runs WHERE filename='raw.mzML'",
        [],
        |row| Ok((row.get(0)?, row.get(1)?)),
    ).unwrap();
    assert_eq!((status.as_str(), taxonomy_query.as_str()), ("hits", "Q1"));
}

#[test]
fn persists_no_hits_and_independent_file_errors() {
    let f = Fixture::new();
    f.register("raw.mzML", &QUERY.replace("PEPMASS=100", "PEPMASS=900"));
    f.register("negative.mzML", QUERY);
    let output = f.run();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let db = f.connection();
    let status: String = db.query_row("SELECT status FROM annotation_runs WHERE filename='raw.mzML'", [], |r| r.get(0)).unwrap();
    assert_eq!(status, "no_hits");
    assert_eq!(db.query_row("SELECT COUNT(*) FROM annotation_hits", [], |r| r.get::<_, i64>(0)).unwrap(), 0);
    assert_eq!(db.query_row("SELECT COUNT(*) FROM annotation_runs WHERE filename='negative.mzML'", [], |r| r.get::<_, i64>(0)).unwrap(), 0);
    f.register("raw.mzML", "bad MGF");
    let output = f.run();
    assert!(!output.status.success());
    assert_eq!(db.query_row("SELECT status FROM annotation_runs ORDER BY id DESC LIMIT 1", [], |r| r.get::<_, String>(0)).unwrap(), "error");
}

#[test]
fn massive_filename_column_uses_metadata_polarity_before_registration_or_taxon() {
    let f = Fixture::new();
    let db = f.connection();
    db.execute("UPDATE sample_rows SET attributes_json='{\"ionization_mode\":\"positive\"}' WHERE row_number=1", []).unwrap();
    db.execute("UPDATE sample_rows SET attributes_json='{\"ionization_mode\":\"negative\"}',taxon_id=NULL WHERE row_number=3", []).unwrap();
    db.execute("UPDATE spectrum_files SET column_name='filename' WHERE row_number IN (1,3)", []).unwrap();
    f.register("raw.mzML", QUERY);

    let output = f.run();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert!(String::from_utf8_lossy(&output.stdout).contains("files=3 viable=1 skipped=2"));
    assert_eq!(db.query_row("SELECT status FROM annotation_runs WHERE filename='raw.mzML'", [], |r| r.get::<_, String>(0)).unwrap(), "hits");
    assert_eq!(db.query_row("SELECT count(*) FROM annotation_runs WHERE filename='negative.mzML'", [], |r| r.get::<_, i64>(0)).unwrap(), 0);

    db.execute("UPDATE taxon_resolutions SET qid=NULL,error='unresolved'", []).unwrap();
    let output = f.run();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("unresolved"));
    assert_eq!(db.query_row("SELECT count(*) FROM annotation_runs WHERE filename='negative.mzML'", [], |r| r.get::<_, i64>(0)).unwrap(), 0);

    db.execute("UPDATE taxon_resolutions SET qid='Q1',error=NULL", []).unwrap();
    f.register("raw.mzML", &QUERY.replace("CHARGE=1+", "CHARGE=1-"));
    let output = f.run();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("negative polarity query MGF"));
    assert_eq!(db.query_row("SELECT count(*) FROM annotation_runs WHERE filename='negative.mzML'", [], |r| r.get::<_, i64>(0)).unwrap(), 0);
}

#[test]
fn unknown_explicit_mode_is_a_file_error_not_a_positive_search() {
    let f = Fixture::new();
    let db = f.connection();
    db.execute("UPDATE sample_rows SET attributes_json='{\"ionization_mode\":\"both\"}' WHERE row_number=1", []).unwrap();
    db.execute("UPDATE spectrum_files SET column_name='filename' WHERE row_number=1", []).unwrap();
    f.register("raw.mzML", QUERY);
    let output = f.run();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("unsupported ionization_mode"));
    let (status, error): (String, String) = db.query_row("SELECT status,error FROM annotation_runs WHERE filename='raw.mzML'", [], |r| Ok((r.get(0)?,r.get(1)?))).unwrap();
    assert_eq!(status, "error");
    assert!(error.contains("both"));
    assert_eq!(db.query_row("SELECT count(*) FROM annotation_hits", [], |r| r.get::<_, i64>(0)).unwrap(), 0);
    db.execute("UPDATE sample_rows SET attributes_json='{\"ionization_mode\":null}' WHERE row_number=1", []).unwrap();
    let output = f.run();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("unsupported ionization_mode"));
    assert_eq!(db.query_row("SELECT count(*) FROM annotation_runs WHERE filename='raw.mzML' AND status='error'", [], |r| r.get::<_, i64>(0)).unwrap(), 2);
}

#[test]
fn requires_registered_viable_files_and_resolved_lotus_taxon() {
    let f = Fixture::new();
    let output = f.run();
    assert!(!output.status.success());
    assert_eq!(output.status.code(), Some(1), "zero viable files is a fatal setup error");
    assert!(String::from_utf8_lossy(&output.stderr).contains("zero viable"));
    f.register("raw.mzML", QUERY);
    f.connection().execute("UPDATE taxon_resolutions SET qid=NULL,error='unresolved'", []).unwrap();
    let output = f.run();
    assert!(!output.status.success());
    assert_eq!(output.status.code(), Some(2), "recorded file errors are retryable");
    assert!(String::from_utf8_lossy(&output.stderr).contains("unresolved"));
    f.connection().execute("UPDATE taxon_resolutions SET qid='Q999',error=NULL", []).unwrap();
    f.connection().execute("UPDATE taxa SET name='Missing taxon'", []).unwrap();
    let output = f.run();
    assert!(!output.status.success());
    assert_eq!(output.status.code(), Some(2), "missing LOTUS coverage is recorded per file");
    assert!(String::from_utf8_lossy(&output.stderr).contains("LOTUS"));
}

#[test]
fn missing_database_is_never_created() {
    let f = Fixture::new();
    let missing = f.dir.path().join("missing.sqlite");
    let output = Command::new(env!("CARGO_BIN_EXE_hocofaisan")).args(["annotate", "--db", missing.to_str().unwrap(), "--library", f.dir.path().join("library.mgf").to_str().unwrap(), "--lotus-csv", f.dir.path().join("lotus.csv").to_str().unwrap(), "--config", f.dir.path().join("config.toml").to_str().unwrap()]).output().unwrap();
    assert!(!output.status.success());
    assert!(!Path::new(&missing).exists());
}

#[test]
fn file_failures_do_not_erase_successful_annotations() {
    let f = Fixture::new();
    let db = f.connection();
    db.execute("INSERT INTO sample_rows VALUES(1,4,'second',1,'{\"sample_type\":\"sample\"}')", []).unwrap();
    db.execute("INSERT INTO spectrum_files VALUES(1,'second.mzML',4,'positive_filename','second.mzML')", []).unwrap();
    f.register("raw.mzML", QUERY);
    f.register("second.mzML", "not an MGF");
    let output = f.run();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("second.mzML"));
    let statuses: Vec<(String, String)> = db.prepare("SELECT filename,status FROM annotation_runs ORDER BY filename").unwrap()
        .query_map([], |r| Ok((r.get(0)?,r.get(1)?))).unwrap().map(Result::unwrap).collect();
    assert_eq!(statuses, [("raw.mzML".into(), "hits".into()), ("second.mzML".into(), "error".into())]);
    assert_eq!(db.query_row("SELECT COUNT(*) FROM annotation_hits", [], |r| r.get::<_, i64>(0)).unwrap(), 2);
}

#[test]
fn rejects_mutated_mgf_and_nonpositive_library_declaration() {
    let f = Fixture::new();
    f.register("raw.mzML", QUERY);
    fs::write(f.dir.path().join("raw.mzML.mgf"), QUERY.replace("FEATURE_ID=1", "FEATURE_ID=5")).unwrap();
    let output = f.run();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("re-register"));
    let db = f.connection();
    assert_eq!(db.query_row("SELECT is_current FROM annotation_run_status", [], |r| r.get::<_, i64>(0)).unwrap(), 0);
    fs::write(f.dir.path().join("config.toml"), CONFIG.replace("library_polarity = 'positive'", "library_polarity = 'negative'")).unwrap();
    let output = f.run();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("positive"));
}

#[test]
fn records_no_hit_features_alongside_ranked_hits() {
    let f = Fixture::new();
    let two_features = format!("{QUERY}{}", QUERY.replace("FEATURE_ID=1", "FEATURE_ID=2").replace("PEPMASS=100", "PEPMASS=900"));
    f.register("raw.mzML", &two_features);
    let output = f.run();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let db = f.connection();
    let features: Vec<(String, String, i64)> = db.prepare("SELECT feature_id,status,hit_count FROM annotation_features ORDER BY feature_id").unwrap()
        .query_map([], |r| Ok((r.get(0)?,r.get(1)?,r.get(2)?))).unwrap().map(Result::unwrap).collect();
    assert_eq!(features, [("1".into(),"hits".into(),2),("2".into(),"no_hits".into(),0)]);
}

#[test]
fn reingestion_does_not_delete_historical_run_or_hits() {
    let f = Fixture::new();
    f.register("raw.mzML", QUERY);
    assert!(f.run().status.success());
    let db = f.connection();
    db.execute("DELETE FROM processed_spectra WHERE filename='raw.mzML'", []).unwrap();
    db.execute("DELETE FROM spectrum_files WHERE filename='raw.mzML'", []).unwrap();
    assert_eq!(db.query_row("SELECT COUNT(*) FROM annotation_runs", [], |r| r.get::<_, i64>(0)).unwrap(), 1);
    assert_eq!(db.query_row("SELECT COUNT(*) FROM annotation_hits", [], |r| r.get::<_, i64>(0)).unwrap(), 2);
    assert_eq!(db.query_row("SELECT is_current FROM annotation_run_status", [], |r| r.get::<_, i64>(0)).unwrap(), 0);
}

#[test]
fn unchanged_successful_file_is_not_searched_again_on_resume() {
    let f = Fixture::new();
    f.register("raw.mzML", QUERY);
    assert!(f.run().status.success());
    let resumed = f.run();
    assert!(resumed.status.success(), "{}", String::from_utf8_lossy(&resumed.stderr));
    let count: i64 = f.connection().query_row("SELECT count(*) FROM annotation_runs", [], |row| row.get(0)).unwrap();
    assert_eq!(count, 1);
    assert!(String::from_utf8_lossy(&resumed.stdout).contains("reused=1"));
}

#[test]
fn files_commit_independently_and_failed_files_retry_on_resume() {
    let f = Fixture::new();
    let db = f.connection();
    db.execute("INSERT INTO sample_rows VALUES(1,4,'second',1,'{\"sample_type\":\"sample\"}')", []).unwrap();
    db.execute("INSERT INTO spectrum_files VALUES(1,'second.mzML',4,'positive_filename','second.mzML')", []).unwrap();
    db.execute("INSERT INTO sample_rows VALUES(1,5,'third',1,'{\"sample_type\":\"sample\"}')", []).unwrap();
    db.execute("INSERT INTO spectrum_files VALUES(1,'third.mzML',5,'positive_filename','third.mzML')", []).unwrap();
    f.register("raw.mzML", QUERY);
    f.register("second.mzML", "not an MGF");
    f.register("third.mzML", &QUERY.replace("PEPMASS=100", "PEPMASS=900"));

    let first = f.run();
    assert!(!first.status.success());
    assert!(String::from_utf8_lossy(&first.stdout).contains("hit_files=1 no_hit_files=1 total_hits=2 errors=1"));
    let runs: Vec<(String, String, Option<String>)> = db.prepare("SELECT filename,status,error FROM annotation_runs ORDER BY id").unwrap()
        .query_map([], |r| Ok((r.get(0)?,r.get(1)?,r.get(2)?))).unwrap().map(Result::unwrap).collect();
    assert_eq!(runs.len(), 3);
    assert_eq!((&runs[0].0[..], &runs[0].1[..]), ("raw.mzML", "hits"));
    assert_eq!((&runs[1].0[..], &runs[1].1[..]), ("second.mzML", "error"));
    assert!(runs[1].2.as_ref().unwrap().contains("MGF has no complete MS2 spectra"));
    assert_eq!((&runs[2].0[..], &runs[2].1[..]), ("third.mzML", "no_hits"));

    f.register("second.mzML", QUERY);
    let resumed = f.run();
    assert!(resumed.status.success(), "{}", String::from_utf8_lossy(&resumed.stderr));
    assert!(String::from_utf8_lossy(&resumed.stdout).contains("reused=2 hit_files=2 no_hit_files=1 total_hits=4 errors=0"));
    assert_eq!(db.query_row("SELECT count(*) FROM annotation_runs", [], |r| r.get::<_, i64>(0)).unwrap(), 4);
    assert_eq!(db.query_row("SELECT count(*) FROM annotation_hits", [], |r| r.get::<_, i64>(0)).unwrap(), 4);
    assert_eq!(db.query_row("SELECT status FROM annotation_current_runs WHERE filename='second.mzML'", [], |r| r.get::<_, String>(0)).unwrap(), "hits");
}

