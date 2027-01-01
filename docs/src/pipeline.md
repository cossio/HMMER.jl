# The search pipeline

The comparison of a profile and a sequence goes through several stages. The first ones are fast filters, which discard most of the sequences that are not homologous. Only the few that pass get the complete calculation. This page describes what each stage does, what the numbers in the results come from, and which options change them.

The names of options are those of [`HMMER.search`](@ref) and [`HMMER.hmmsearch`](@ref), and are the same in the other searches.

| Stage | Passes if | Option |
|:------|:----------|:-------|
| MSV filter | P-value ≤ 0.02 | `F1` |
| Bias filter | P-value ≤ 0.02, after a correction | `F1`, `nobias` |
| Viterbi filter | P-value ≤ 0.001 | `F2` |
| Forward filter | P-value ≤ 1e-5 | `F3` |
| Domains, alignments and final scores | | `nonull2`, `seed` |
| Thresholds | E-value or score | [`E`, `T`, `incE`, ...](@ref Thresholds) |

`max=true` turns off all the filters. The search is then much slower, and a little more sensitive.

The field `counts` of a [`HMMER.SearchResult`](@ref) has how many sequences passed each filter. So does the end of the report, where it is compared to the number expected if no sequence were homologous:

```@example
using HMMER: HMMER #hide
file(name) = joinpath(pkgdir(HMMER), "test", "data", name) #hide
globins = HMMER.build(HMMER.read_msa(file("globins4.sto")); name="globins4") #hide
random = HMMER.emit(HMMER.build(HMMER.Sequence("unrelated", "MKWVTFISLLFLFSSAYSRGVFRR")), 20_000; profile=true, L=150, seed=1) #hide
report = sprint(HMMER.write_results, HMMER.search(globins, vcat(HMMER.read_sequences(file("globins45.fa")), random))) #hide
foreach(println, Iterators.filter(line -> occursin(r"^(Query model|Target seq|Passed|Initial|Domain search)", line), eachline(IOBuffer(report)))) #hide
```

This search is of 45 globins among 20,000 random sequences that are not related to them.

## Null model

The score of a sequence compares two hypotheses: that the profile generated it, and that it is a random sequence. The **null model** is the second one. It makes sequences of the same average length as the target, with residues that are independent and have the average frequencies of Swiss-Prot, or equal frequencies for nucleic acids. The score is the logarithm in base 2 of the ratio of both probabilities, in bits.

## MSV filter

The MSV filter ("multiple segment Viterbi") finds the best score of one or more alignments without gaps. It is what makes the searches fast: scores are numbers of 8 bits, and the processor works on many at once. Their distribution is known, so that the score gives a P-value, and by default 2% of unrelated sequences are expected to pass.

Homologs with many scattered insertions and deletions can fail this filter. A larger `F1`, such as 0.05, lets more sequences pass, and `F1=1` lets all.

## Bias filter

Some profiles and sequences have an unusual composition: for example, those rich in cysteine, or membrane proteins. They can get high scores only for this reason, and too many unrelated sequences would pass the filters. So the score is calculated again with another null model, which can switch between the usual composition and that of the profile. The sequence has to pass the same threshold `F1`. The next filters use this null model too, but the final scores don't.

`nobias=true` turns off this filter, which sometimes discards a true homolog. Do it if you know that the composition is not a problem.

## Viterbi filter

This one finds the score of the best alignment, now with gaps, with numbers of 16 bits. About 0.1% of unrelated sequences pass.

## Forward filter

The Forward algorithm adds up the probabilities of all the possible alignments of the sequence to the profile, with 32-bit floating-point numbers. About 1 of 100,000 unrelated sequences pass. The score of the sequence in the results comes from this calculation.

## Domains

Sequences that get here are very likely to match the profile, in one or more domains. To find them:

1. The Backward algorithm, together with Forward, gives the probability that an alignment starts or ends at each residue. The sum of the probabilities of starting is the **expected number of domains** (`exp`).
2. The sequence is divided into **regions** with a high probability of being in a domain (`reg`). Usually, each has one domain, and its limits are the **envelope** of the domain.
3. If a region seems to have several domains, because they are close or weak, 200 alignments are sampled at random according to their probabilities and grouped by their positions (`clu`). Each large group gives an envelope. These can overlap (`ov`) if there is more than one good way to divide the region.

The random numbers in the last step are the same each time, so that the results are reproducible. With `seed=0`, they are different in each run.

The abbreviations are columns in [the table of targets](@ref "Table of targets"). The expected number of domains, the number of regions, that of envelopes (`env`) and that of domains (`dom`) should be similar. If they are not, the sequence may be repetitive.

## Alignments

Each envelope is aligned to the whole profile, as if it had exactly one domain. The Forward and Backward algorithms give the probability that each residue is aligned to each position of the profile. The alignment shown is the one with **maximum expected accuracy**: that with the highest sum of these probabilities. It is usually similar to the most probable alignment, but not always the same.

This step needs an amount of memory proportional to the length of the profile times that of the envelope. This only matters if both are very long, such as in a search of titin against itself. Targets of more than 100,000 residues are an error in protein searches.

## Biased composition

The final scores have a correction for biased composition, which is the column `bias`. It compares each domain with a third null model, the **null2** model, that has the average composition of the positions of the profile that the domain is aligned to. Because it needs the alignments, it is applied at the end. `nonull2=true` turns it off.

## E-values

The P-value of a score ``s`` is the probability that an unrelated sequence has at least that score. For Forward scores, it is ``e^{-\lambda(s-\tau)}``, with the parameters ``\tau`` and ``\lambda`` of the profile, from its [calibration](@ref "8. Calibration"). The E-value is the P-value times the number of targets `Z`. That of a domain is calculated in the same way, from its own score. For the conditional E-value, the number is `domZ`, that of the targets reported.

If you split a database into parts to search them separately, set `Z` to the total number of sequences, so that the E-values are those of the complete search.

## Searches of DNA

[`HMMER.search_dna`](@ref), [`HMMER.nhmmer`](@ref) and their counterparts for databases of profiles use the same stages, with these changes:

- The first filter, called SSV ("single segment Viterbi"), looks for places of the sequence with good alignments without gaps, instead of a score of the whole sequence. Windows around them, merged if they overlap, go to the next filters. So counts are of residues, not of sequences.
- The default thresholds of the Viterbi and Forward filters are 0.003 and 3e-5.
- `max=true` doesn't turn off the first filter.
- Each envelope is a separate hit. There are no domains.
- The composition of the sequence around each envelope is taken into account before the alignment, and not after. Otherwise, alignments would extend into the simple repeats that are common in DNA.
- The E-value depends on the total length of the sequences, and of both strands if they are searched.
