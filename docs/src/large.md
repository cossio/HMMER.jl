# Large searches

## Threads

Searches use all the threads of the Julia session. Start it with as many as the processor has cores:

```
julia --threads=auto
```

The argument `threads` uses fewer, as does `cpu` in the functions named like the programs. The results don't depend on the number of threads.

There is no support for MPI. To use several computers, divide the queries among them. If you divide the sequences instead, set `Z` to their total number, so that the E-values are those of the complete search.

## Files larger than memory

Give the path of the file to the functions, instead of reading it first. A FASTA file is then read while it is searched, and it can be much larger than memory:

```julia
result = HMMER.search(hmm, "uniref90.fasta")
```

Files in other formats, and those compressed with gzip, are read completely into memory, so convert large ones to plain FASTA first. Searches of DNA read any file little by little, but at least a whole sequence at once.

## Many queries

With many profiles, give them all to the same call. This is faster than a loop, because each part of the sequences is read once for a group of profiles. To avoid having all the results in memory, pass a function as the first argument, and it is called with each result. An [`HMMER.HMMReader`](@ref) also avoids having all the profiles in memory:

```julia
open("hits.tsv", "w") do io
    HMMER.search(HMMER.HMMReader("Pfam-A.hmm"), "proteome.fasta"; cut_ga=true) do result
        for hit in result, domain in hit.domains
            domain.included || continue
            println(io, join((result.query.name, hit.name, domain.env_from, domain.env_to, domain.score), '\t'))
        end
    end
end
```

[`HMMER.scan`](@ref), [`HMMER.search_dna`](@ref), [`HMMER.scan_dna`](@ref) and [`HMMER.search_iteratively`](@ref) take a function in the same way. To process sequences one at a time, use a [`HMMER.SequenceReader`](@ref).

To annotate many sequences with many profiles, `search` is usually faster than `scan`; see [`hmmscan` or `hmmsearch`?](@ref). For `scan`, prepare the database with [`HMMER.hmmpress`](@ref) once. To use only some of its profiles, get them with [`HMMER.fetch_hmm`](@ref):

```julia
families = [HMMER.fetch_hmm("Pfam-A.hmm", name) for name in ("fn3", "Pkinase")]
results = HMMER.search(families, "proteome.fasta")
```

## Speed

- The time grows in proportion to the length of the profile and to the total length of the sequences.
- `max=true` turns off the filters, and makes a search many times slower. Try a larger `F1` first.
- If few sequences should pass the filters but many do, look at the composition of the profile: the field `counts` of the result and [`HMMER.model_statistics`](@ref) help. A [mask](@ref "Mask positions") may solve it.
- The first call in a session takes longer, since Julia compiles some code. For many small searches, use one session instead of starting Julia for each one.
