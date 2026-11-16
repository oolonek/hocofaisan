# hocofaisan

Hocofaisan compares extracted MS2 spectra with a reference library and ranks possible chemical matches. A **candidate hit is not confirmation** that a chemical is present in a sample; its score and taxonomic support help researchers decide what to investigate.

The name refers to the great curassow (*[Crax rubra](https://www.catalogueoflife.org/data/taxon/6BC9P)*; [Wikidata](https://www.wikidata.org/wiki/Q572638)), a bird found in Central and South America.

[![Great curassow in Costa Rica](https://thumb.wikimedia.org/wikipedia/commons/thumb/5/5a/Crax_rubra_355808888.jpg/330px-Crax_rubra_355808888.jpg)](https://commons.wikimedia.org/wiki/File:Crax_rubra_355808888.jpg)
Photo by Alina Martin; [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ([Wikimedia Commons source](https://commons.wikimedia.org/wiki/File:Crax_rubra_355808888.jpg)).

## In the flock

Peregrino holds sample records and registered spectra, Cunaguaro resolves the organisms named in those records, and Picoto extracts features and query spectra from raw acquisitions. Hocofaisan searches those spectra and stores candidate hits and their supporting evidence in the same database. [Mato](../mato/README.md) can coordinate the workflow.

## Start here

First make sure your positive-mode spectra are registered and your reference library and organism metadata are ready. Then follow the [reference preparation and annotation guide](TECHNICAL.md#reference-preparation-and-annotation); negative-mode annotation is not supported.

## Learn more

The [technical guide](TECHNICAL.md) explains reference requirements, positive-only rules, scores, partial outcomes, retries, and how to inspect annotation history.
