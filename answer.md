# Purpose and Outputs of Viral Genome Cataloger

## Purpose of the Repository
The **Viral Genome Cataloger** (or `viral-genome-cataloger`) is a bioinformatic pipeline designed to **dereplicate** viral genome sequences and establish non-redundant catalogs of **Viral Operational Taxonomic Units (vOTUs)**.

In a viral discovery workflow, it acts as the "Librarian" (downstream), organizing the output from the "Miner" (upstream, e.g., Viro-Flow). Its primary goal is to take a collection of viral genomes (often fragmented or redundant) and group them into species-level clusters using a rigorous **Greedy Representative (Star Topology)** clustering algorithm. This prevents "chaining" artifacts where distinct viruses are incorrectly grouped together.

## What the User Will Have by Running This Repo
By running this repository on a set of input viral genome files (FASTA format), the user will obtain the following key outputs in their specified output directory:

1.  **`catalog_vOTU_catalog.fasta`** (Primary Output):
    *   A single FASTA file containing one representative sequence for each distinct viral species (vOTU).
    *   This is the clean, non-redundant reference catalog.

2.  **`catalog_clusters.tsv`**:
    *   A tab-separated table mapping each representative sequence (the "seed") to all the other sequences in its cluster.
    *   This allows the user to trace back which original input sequences belong to which vOTU.

3.  **`skani_results.txt`**:
    *   The raw output from `skani`, containing the all-vs-all Average Nucleotide Identity (ANI) comparisons used to determine the clusters.

4.  **`all_genomes.fa`**:
    *   A concatenated file containing all the input sequences that were processed by the pipeline.

## Key Technical Details
*   **Algorithm**: Uses a greedy star-topology clustering approach (defaulting to 95% ANI and 85% coverage) to ensure high-quality species demarcation.
*   **Performance**: Leverages `skani` for ultra-fast ANI calculations, making it suitable for large datasets.
*   **Integration**: Specifically optimized to ingest output from the "Viro-Flow" pipeline but works with any standard viral FASTA files.
