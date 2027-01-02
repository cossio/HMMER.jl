# Masking regions of an alignment, so that models built from it ignore their residues.

"""
    match_columns(msa; options...) -> Vector{Int}

The columns of an alignment that become match states of a model: element `k` is the column of match
state `k`. Options are those of [`build`](@ref).
"""
match_columns(msa::MSA; abc::Union{Alphabet, Nothing} = nothing, options...) =
    match_columns!(digital_copy(msa, abc), BuildOptions(; options...))

"Like `match_columns`, but sets weights and marks fragments in the alignment."
function match_columns!(msa::MSA, options::BuildOptions)
    relative_weights!(msa, options)
    mark_fragments!(msa, options.fragthresh)
    return findall(model_columns(msa, options))
end

"An alignment that can be modified, with its residues as digital codes."
function digital_copy(msa::MSA, abc::Union{Alphabet, Nothing} = nothing)
    abc = something(abc, guess_alphabet(msa), Some(nothing))
    isnothing(abc) && fail("couldn't guess the alphabet of the alignment")
    return digitize!(copy_for_editing(msa), abc)
end

"""
    mask(msa, ranges; model=false, append=false, options...) -> MSA

Mask some columns of an alignment, as `alimask` does. In a model built from the result, the match
states of these columns have the background probabilities. This is useful for regions that give
spurious hits, such as simple repeats.

`ranges` are ranges of columns or, with `model=true`, of match states. In that case, `options` are those of
[`build`](@ref), and should be the same that will be used to build the model. The mask is the field
`mm` of the alignment, where masked columns have an `m`. With `append=true`, those that it already
has are kept.
"""
function mask(msa::MSA, ranges; model::Bool = false, append::Bool = false, abc::Union{Alphabet, Nothing} = nothing, options...)
    return mask!(digital_copy(msa, abc), ranges, model ? BuildOptions(; options...) : nothing, append)
end

function mask!(msa::MSA, ranges, options::Union{BuildOptions, Nothing}, append::Bool)
    isnothing(options) && check_ranges(ranges, msa.alen, "alignment length")
    old = append ? msa.mm : nothing
    mm = isnothing(old) ? fill(UInt8('.'), msa.alen) : copy(old)
    if !isnothing(options)
        columns = match_columns!(msa, options)
        check_ranges(ranges, length(columns), "computed model length")
        ranges = [columns[first(r)]:columns[last(r)] for r in ranges]
    end
    foreach(r -> mm[r] .= UInt8('m'), ranges)
    msa.mm = mm
    return msa
end

function check_ranges(ranges, n::Int, what)
    for r in ranges
        isempty(r) && fail("range ", r, " is empty")
        first(r) >= 1 || fail("Mask ranges can not start before position 1; start ", first(r), " is invalid")
        last(r) <= n || fail("Maximum mask range ", last(r), " exceeds ", what, " ", n)
    end
    return nothing
end
