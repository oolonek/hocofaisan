# hocofaisan

Hocofaisan compares extracted MS2 spectra with a reference library and ranks possible chemical matches. A **candidate hit is not confirmation** that a chemical is present in a sample; its score and taxonomic support help researchers decide what to investigate.

The flock turns mass-spectrometry samples and measurements into traceable evidence for possible chemical matches; it can also export a knowledge graph. Hocofaisan contributes ranked candidates and the evidence behind them. Start with the [flock overview](https://github.com/oolonek/isla-gabriola-flock/blob/main/README.md) to see how the tools fit together.

The name refers to the great curassow (*[Crax rubra](https://www.catalogueoflife.org/data/taxon/6BC9P)*; [Wikidata](https://www.wikidata.org/wiki/Q572638)), a bird found in Central and South America.

[![Great curassow in Costa Rica](https://thumb.wikimedia.org/wikipedia/commons/thumb/5/5a/Crax_rubra_355808888.jpg/330px-Crax_rubra_355808888.jpg)](https://commons.wikimedia.org/wiki/File:Crax_rubra_355808888.jpg)
Photo by Alina Martin; [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ([Wikimedia Commons source](https://commons.wikimedia.org/wiki/File:Crax_rubra_355808888.jpg)).

## In the flock

Peregrino holds sample records and registered spectra, Cunaguaro resolves the organisms named in those records, and Picoto extracts features and query spectra from raw acquisitions. Hocofaisan stores candidate hits and their supporting evidence in the same database. [Mato](https://github.com/oolonek/mato/blob/master/README.md) can coordinate the workflow.

## Start here

After the overview, follow the [reference preparation and annotation guide](TECHNICAL.md#reference-preparation-and-annotation) for requirements and instructions; annotation supports positive-mode spectra only.

## Learn more

The [technical guide](TECHNICAL.md) explains reference requirements, positive-only rules, scores, partial outcomes, retries, and how to inspect annotation history.

Hocofaisan is available under either the [MIT license](LICENSE-MIT) or the [Apache 2.0 license](LICENSE-APACHE).

*Naming note: For new species names, we take inspiration from [colonizer](https://crates.io/crates/colonizer)'s `inspire` mode, which suggests names from the Catalogue of Life, rather than inventing each crate name ourselves.*
