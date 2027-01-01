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
