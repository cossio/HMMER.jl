# Output tables

The tables are meant to be read by other programs. They have one line for each hit or domain, and fields separated by spaces. Lines that start with `#` are comments. The functions named like the programs write them to files, and the functions below write them from a result.

In Julia, it is easier to use the [`HMMER.Hit`](@ref)s and [`HMMER.Domain`](@ref)s of the result. The last column of these tables has the field with the same number: `h` is a hit, and `d` one of `h.domains`.

!!! tip "Parsing the tables"
    Split the lines at spaces, and not at fixed columns, as long names move the columns to the right. The description is the last field and can have spaces, so limit the number of fields: 19 in the table of targets, for example.

    ```julia
    rows = [split(line; limit=19) for line in eachline(hits.tblout) if !startswith(line, '#')]
    ```

"Target" and "query" depend on the program. In `hmmsearch` the query is a profile, and the targets are sequences. In `hmmscan` it is the other way around.

## Table of targets

The option `--tblout` of the programs, the field `tblout` of the results of their functions, and [`HMMER.write_target_table`](@ref). There is one line for each target, the most significant first.

```@example tables
using HMMER: HMMER #hide
file(name) = joinpath(pkgdir(HMMER), "test", "data", name) #hide
fn3 = HMMER.build(HMMER.read_msa(file("fn3.sto"))) #hide
result = HMMER.search(fn3, file("7LESS_DROME")) #hide
HMMER.write_target_table(stdout, result)
```

| | Column | Meaning | In Julia |
|--:|:-----|:--------|:---------|
| 1 | target name | | `h.name` |
| 2 | accession | of the target, or `-` if it has none | `h.acc` |
| 3 | query name | | `result.query.name` |
| 4 | accession | of the query, or `-` if it has none | `result.query.acc` |
| 5 | E-value, full sequence | expected number of false positives with this score or better, for this query. With many queries, multiply it by their number to control the errors of all | `h.evalue` |
| 6 | score, full sequence | in bits, with the correction for biased composition | `h.score` |
| 7 | bias, full sequence | that correction. If it is as large as the score, suspect a false positive | `h.bias` |
| 8 | E-value, best domain | as if the sequence had only its best domain. If this is not significant and the other is, several weak domains add up, or the sequence is repetitive | `h.domains[h.best_domain].i_evalue` |
| 9 | score, best domain | | `h.domains[h.best_domain].score` |
| 10 | bias, best domain | | `h.domains[h.best_domain].bias` |
| 11 | exp | expected number of domains | `h.expected_domains` |
| 12 | reg | number of regions with domains | `h.nregions` |
| 13 | clu | number of regions that seemed to have several domains | `h.nclustered` |
| 14 | ov | number of envelopes that overlap others | `h.noverlaps` |
| 15 | env | number of envelopes | `h.nenvelopes` |
| 16 | dom | number of domains | `length(h.domains)` |
| 17 | rep | number of them that satisfy the reporting thresholds | `count(d -> d.reported, h.domains)` |
| 18 | inc | number of them that satisfy the inclusion thresholds | `count(d -> d.included, h.domains)` |
| 19 | description of target | free text, or `-` | `h.desc` |

Columns 11 to 18 come from the steps explained in [Domains](@ref).

## Table of domains

The option `--domtblout`, the field `domtblout`, and [`HMMER.write_domain_table`](@ref). There is one line for each domain that satisfies the reporting thresholds.

```@example tables
HMMER.write_domain_table(stdout, result)
```

| | Column | Meaning | In Julia |
|--:|:-----|:--------|:---------|
| 1, 2 | target name, accession | | `h.name`, `h.acc` |
| 3 | tlen | length of the target, in residues or positions of the profile | |
| 4, 5 | query name, accession | | `result.query.name`, `result.query.acc` |
| 6 | qlen | length of the query | `length(result.query)` |
| 7, 8, 9 | E-value, score, bias | of the full sequence, with all its domains | `h.evalue`, `h.score`, `h.bias` |
| 10, 11 | #, of | number of this domain, and how many there are in the target | |
| 12 | c-Evalue | conditional E-value: given that the reported targets are true homologs, how many more domains with this score are expected by chance | `d.c_evalue` |
| 13 | i-Evalue | independent E-value: that of the target if this were its only domain | `d.i_evalue` |
| 14, 15 | score, bias | of this domain, in bits | `d.score`, `d.bias` |
| 16, 17 | from, to (hmm coord) | positions of the profile in the alignment | `d.alignment.hmm_from`, `d.alignment.hmm_to` |
| 18, 19 | from, to (ali coord) | residues of the sequence in the alignment | `d.alignment.seq_from`, `d.alignment.seq_to` |
| 20, 21 | from, to (env coord) | envelope of the domain in the sequence | `d.env_from`, `d.env_to` |
| 22 | acc | mean probability of the aligned residues of being in the right place, from 0 to 1 | `d.accuracy` |
| 23 | description of target | free text, or `-` | `h.desc` |

In Julia, `d.alignment.model_length` and `d.alignment.seq_length` are the lengths of the profile and of the sequence. To annotate a sequence, use the coordinates of the envelope.

## Table of hits in DNA

The option `--tblout` of `nhmmer` and `nhmmscan`, the field `tblout`, and also [`HMMER.write_target_table`](@ref). There is one line for each hit, and a sequence can have many. `d` is the only domain of the hit.

```@example tables
made1 = HMMER.build(HMMER.read_msa(file("MADE1.sto"))) #hide
dna = HMMER.search_dna(made1, file("dna_target.fa")) #hide
HMMER.write_target_table(stdout, dna)
```

| | Column | Meaning | In Julia |
|--:|:-----|:--------|:---------|
| 1, 2 | target name, accession | | `h.name`, `h.acc` |
| 3, 4 | query name, accession | | `dna.query.name`, `dna.query.acc` |
| 5, 6 | hmmfrom, hmm to | positions of the profile in the alignment | `d.alignment.hmm_from`, `d.alignment.hmm_to` |
| 7, 8 | alifrom, ali to | residues of the sequence in the alignment; they decrease on the reverse strand | `d.alignment.seq_from`, `d.alignment.seq_to` |
| 9, 10 | envfrom, env to | envelope of the hit in the sequence | `d.env_from`, `d.env_to` |
| 11 | sq len | length of the sequence; in `nhmmscan`, it is `modlen`, that of the profile | `d.alignment.seq_length` |
| 12 | strand | `+` or `-` | |
| 13, 14, 15 | E-value, score, bias | as in the table of targets | `h.evalue`, `h.score`, `h.bias` |
| 16 | description of target | free text, or `-` | `h.desc` |

## Other tables

- `pfamtblout`, from [`HMMER.write_pfam_table`](@ref), is a shorter format that Pfam uses. It has a table of sequences and another of domains, both ordered by significance.
- `dfamtblout`, from [`HMMER.write_dfam_table`](@ref), is the same for DNA, as Dfam uses it. It has the columns of the table of hits, in another order.
- `aliscoresout`, from [`HMMER.write_alignment_scores`](@ref), has what each column of the alignments contributes to the score, for DNA.
