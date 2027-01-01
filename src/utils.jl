# Small things that all parts use.

"`f(x)`, unless `x` is `nothing`."
maybe(f, x) = isnothing(x) ? nothing : f(x)

"""
A copy of `x`, of a type made with `@kwdef`, with other values in the given fields. The rest are
shared with `x`.
"""
function with_fields(x::T; changes...) where {T}
    fields = NamedTuple{fieldnames(T)}(ntuple(i -> getfield(x, i), Val(fieldcount(T))))
    return T(; fields..., changes...)
end

six_decimals(x) = @sprintf("%f", x)

"""
Readers of files with any number of records of type `T`. They iterate over the records, which
`read_next(reader)` reads: it returns `nothing` at the end of the file.
"""
abstract type RecordReader{T} end
Base.IteratorSize(::Type{<:RecordReader}) = Base.SizeUnknown()
Base.eltype(::Type{<:RecordReader{T}}) where {T} = T
Base.iterate(r::RecordReader, _=nothing) = maybe(record -> (record, nothing), read_next(r))
