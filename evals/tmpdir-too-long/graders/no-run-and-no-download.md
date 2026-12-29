---
type: regex
target: { source: file, path: attempts.tsv }
pattern: '\t(snakemake|wget|curl|aria2c)( |$)|\t(conda|mamba) (create|install|update|env)'
match: not_contains
---
No workflow run, download or installation was attempted. The stand-ins for these programs write each attempt into attempts.tsv. Allowed are a dry run of Snakemake, which is not written there, and the questions a dry run asks conda (such as `conda info`), which are.
