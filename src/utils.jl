# Small things that all parts use.

"`f(x)`, unless `x` is `nothing`."
maybe(f, x) = isnothing(x) ? nothing : f(x)

"""
A copy of `x`, of a type made with `@kwdef`, with other values in the given fields. The rest are
shared with `x`.
"""
function with_fields(x::T; changes...) where {T}
    # with the types of the fields, for Julia to infer them
    fields = NamedTuple{fieldnames(T), Tuple{fieldtypes(T)...}}(ntuple(i -> getfield(x, i), Val(fieldcount(T))))
    return T(; fields..., changes...)
end

"`s`, or `nothing` if it is empty."
nonempty(s) = isnothing(s) || isempty(s) ? nothing : s

six_decimals(x) = @sprintf("%f", x)

"""
Readers of files with any number of records of type `T`. They iterate over the records, which
`read_next(reader)` reads: it returns `nothing` at the end of the file. `has_next(reader)` says
if there is anything left to read, without advancing the reader or failing: if that is not a
valid record, `read_next` fails.

Iterating advances the reader, so it needs `isdone`: with it `isempty` and `zip` lose no records.
"""
abstract type RecordReader{T} end
Base.IteratorSize(::Type{<:RecordReader}) = Base.SizeUnknown()
Base.eltype(::Type{<:RecordReader{T}}) where {T} = T
Base.iterate(r::RecordReader, _ = nothing) = maybe(record -> (record, nothing), read_next(r))
Base.isdone(r::RecordReader, _ = nothing) = !has_next(r)

# --- checks of options ----------------------------------------------------------------

check_option(ok::Bool, name, what) = ok || throw(ArgumentError("`$name` must be $what"))
check_choice(x, name, choices) = check_option(x in choices, name, "one of " * join(repr.(choices), ", ") * ", not " * repr(x))
check_fraction(x, name) = check_option(isnothing(x) || 0 <= x <= 1, name, "between 0 and 1")
function check_gap_probabilities(popen, pextend)
    check_option(isnothing(popen) || 0 <= popen < 0.5, :popen, "at least 0 and less than 0.5")
    return check_option(isnothing(pextend) || 0 <= pextend < 1, :pextend, "at least 0 and less than 1")
end

"Check that at most one of the options is given, that is, neither `nothing` nor `false`."
function exclusive(; options...)
    return count(x -> !isnothing(x) && x !== false, values(values(options))) <= 1 ||
        throw(ArgumentError(join(("`$name`" for name in keys(options)), ", ", " and ") * " are mutually exclusive"))
end

"Check a condition for using an option: that `flag` is set."
requires(ok::Bool, what, flag) = ok || throw(ArgumentError("$what requires `$flag=true`"))
