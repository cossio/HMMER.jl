# Suffix arrays by induced sorting (SA-IS; Nong, Zhang and Chan, 2009).

"""
    suffix_array!(SA, T, K)

Sort the suffixes of `T`, whose elements are between 0 and `K - 1`; the last one is 0, and is the
only zero. Fills `SA`, as long as `T`, with their starting positions, which count from 0.
"""
function suffix_array!(SA::AbstractVector{I}, T::AbstractVector, K::Int) where {I<:Signed}
    n = length(T)
    n == length(SA) || throw(DimensionMismatch("the suffix array must be as long as the text"))
    n == 1 && return fill!(SA, 0)
    # Suffixes are of type S if they are less than the next one, and of type L if they are greater.
    # LMS suffixes are those of type S that come after one of type L.
    lms = BitVector(undef, n)
    fill!(lms, false)
    sizes = zeros(I, K)
    nlms = 0
    @inbounds begin
        stype = true
        sizes[T[n] + 1] += one(I)
        for i in (n - 1):-1:1
            a, b = T[i], T[i + 1]
            sizes[a + 1] += one(I)
            previous = stype
            stype = a < b || a == b && stype
            if previous && !stype
                lms[i + 1] = true
                nlms += 1
            end
        end
    end
    bucket = Vector{I}(undef, K)

    # sort the substrings between LMS positions
    fill!(SA, -one(I))
    bucket_ends!(bucket, sizes)
    @inbounds for i in 1:n
        if lms[i]
            c = T[i] + 1
            SA[bucket[c]] = i - 1
            bucket[c] -= one(I)
        end
    end
    induce!(SA, T, bucket, sizes)

    # name them by their rank
    m = 0
    @inbounds for j in 1:n
        i = SA[j]
        if i >= 0 && lms[i + 1]
            SA[m += 1] = i
        end
    end
    names = view(SA, (m + 1):n)
    fill!(names, -one(I))
    name = zero(I)
    last = -1
    @inbounds for j in 1:m
        i = Int(SA[j])
        if last < 0 || !same_substring(T, lms, i, last)
            name += one(I)
        end
        last = i
        names[i ÷ 2 + 1] = name - one(I)
    end

    # sort the suffixes of the text that consists of these names
    reduced = Vector{I}(undef, m)
    k = 0
    @inbounds for x in names
        x >= 0 && (reduced[k += 1] = x)
    end
    order = view(SA, 1:m)
    if name < m
        suffix_array!(order, reduced, Int(name))
    else
        @inbounds for i in 1:m
            order[reduced[i] + 1] = i - 1
        end
    end

    # induce the order of all suffixes from that of the LMS ones
    k = 0
    @inbounds for i in 1:n
        lms[i] && (reduced[k += 1] = i - 1)
    end
    @inbounds for i in 1:m
        order[i] = reduced[order[i] + 1]
    end
    fill!(view(SA, (m + 1):n), -one(I))
    bucket_ends!(bucket, sizes)
    @inbounds for j in m:-1:1
        i = SA[j]
        SA[j] = -one(I)
        c = T[i + 1] + 1
        SA[bucket[c]] = i
        bucket[c] -= one(I)
    end
    induce!(SA, T, bucket, sizes)
    return SA
end

"Index of the last element of the bucket of each character."
function bucket_ends!(bucket::Vector{I}, sizes::Vector{I}) where {I}
    total = zero(I)
    @inbounds for c in eachindex(sizes)
        bucket[c] = total += sizes[c]
    end
    return bucket
end

"Given sorted LMS suffixes at the ends of their buckets, place those of type L and then those of type S."
function induce!(SA::AbstractVector{I}, T::AbstractVector, bucket::Vector{I}, sizes::Vector{I}) where {I}
    n = length(SA)
    total = one(I)
    @inbounds for c in eachindex(sizes) # first elements
        bucket[c] = total
        total += sizes[c]
    end
    @inbounds for j in 1:n
        i = SA[j]
        i > 0 || continue
        c, next = T[i], T[i + 1]
        if c >= next
            p = bucket[c + 1]
            SA[p] = i - one(I)
            bucket[c + 1] = p + one(I)
        end
    end
    bucket_ends!(bucket, sizes)
    @inbounds for j in n:-1:1
        i = SA[j]
        i > 0 || continue
        c, next = T[i], T[i + 1]
        # with equal characters, the type is that of the next suffix, which tells its place
        if c < next || c == next && bucket[c + 1] < j
            p = bucket[c + 1]
            SA[p] = i - one(I)
            bucket[c + 1] = p - one(I)
        end
    end
    return SA
end

"Whether the substrings from LMS positions `i` and `j` to the next ones are equal."
function same_substring(T::AbstractVector, lms::BitVector, i::Int, j::Int)
    n = length(T)
    d = 0
    @inbounds while true
        a, b = i + d + 1, j + d + 1
        (a > n || b > n || T[a] != T[b]) && return false
        if d > 0
            lms[a] && lms[b] && return true
            lms[a] == lms[b] || return false
        end
        d += 1
    end
end
