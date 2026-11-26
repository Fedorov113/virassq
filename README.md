# VirAssQ

Check the structure of your viral contigs by reusing nucleotide alignments produced during clustering.

## Why?

We were hunting for segments of some RNA viruses when we noticed that some of the segments disappeared during clustering, specifically when tuning MMseqs2 to group fragments with longer contigs. This was important to overcome the multimapping problem. Upon closer investigation, it turned out that some of the contigs were chimeric or composite — combining two segments into one sequence. They also had a signature alignment profile — two stacks with a clear boundary. We decided to score other contigs to check if this pattern resurfaced and found that indeed it did! That's how this algorithm was born. It can be used to quickly screen your contig collection and quarantine suspicious contigs. We aimed to make it conservative to avoid quarantining real sequences.

## How it works

An assembly can join two sequences that occur separately in other contigs.
Their alignments can end and start near the join. VirAssQ scores these
positions, selects peaks and uses the alignments and DIAMOND annotations at
each peak to assign `review` or `quarantine`. A one-sided peak can also
trigger quarantine when many target alignments start or end near it and a
long section of the representative lies beyond it.

![Alignment stacks in a composite contig and a continuous contig](assets/alignment_stacks.png)

Alignment stacks in a composite contig (top) and a continuous contig (bottom). A target alignment spanning the complete boundary window prevents quarantine.

```text
contigs.fa -> cluster-raw-contigs -> saved sequence and alignment databases
                  |                              |
         representatives.fasta            export-search-alignments
                  |                              |
                  |                        alignments.tsv
                  |                              |
                  +------------+-----------------+
                               |
contig_best_hits.parquet ----> screen
                               |
                boundary profiles -> peaks -> representative actions
                                                      |
                              quarantine IDs -> recluster-after-quarantine
                                                      |
                                     filtered databases + new representatives
```

## Run

Install from a local clone (Python 3.11 or later):

```bash
python -m pip install .
```

Use `virassq cluster-raw-contigs` to retain the MMseqs2 sequence and alignment
databases and `virassq export-search-alignments` to produce the screening TSV.
An existing MMseqs2 search can also supply the input alignments.

Provide selected representatives (FASTA or an ID list), MMseqs2 alignments and prepared contig annotations. See [input formats and outputs](docs/input_formats.md) for the required columns.

```bash
virassq screen \
  --representatives representatives.fasta \
  --alignments alignments.tsv \
  --annotations contig_best_hits.parquet \
  --output-directory virassq_output
```

The output directory must be new or empty. Results include boundary tables,
representative actions and a quarantine ID list. Use
`virassq recluster-after-quarantine` to apply that list to the saved databases.
Export the filtered alignments and screen the new representatives again.

Keep the selected round's `representatives.fasta` and `clusters.tsv`
together to build a read-mapping reference in downstream software.

The individual stage commands also support manual inspection of boundary
profiles and alternative representatives. Run `virassq --help` to list them.
