# Clustering of aligned sequences by their pairwise identity.

"Fraction of identical residues between two aligned sequences, relative to the shorter one."
function pairwise_identity(abc::Alphabet, a::Vector{UInt8}, b::Vector{UInt8})
    length(a) == length(b) || throw(ArgumentError("aligned sequences differ in length"))
    K, Kp = abc.K, abc.Kp
    residue(x) = (x != K) & (x < Kp - 2)
    identical = len1 = len2 = 0
    @inbounds @simd for i in eachindex(a, b)
        x, y = a[i], b[i]
        len1 += residue(x)
        len2 += residue(y)
        identical += residue(x) & (x == y)
    end
    len = min(len1, len2)
    return len == 0 ? 0.0 : identical / len
end

"Cluster of each item, by single linkage of those that are `linked`, which must be symmetric, and the number of clusters."
function single_linkage(linked, items::Vector)
    cluster = zeros(Int, length(items))
    unassigned = collect(length(items):-1:1)
    stack = Int[]
    n = 0
    while !isempty(unassigned)
        n += 1
        push!(stack, pop!(unassigned))
        while !isempty(stack)
            v = pop!(stack)
            cluster[v] = n
            for i in length(unassigned):-1:1
                w = unassigned[i]
                linked(items[v], items[w]) || continue
                unassigned[i] = unassigned[end]
                pop!(unassigned)
                push!(stack, w)
            end
        end
    end
    return cluster, n
end

"The same for the sequences of an alignment that are at least `maxid` identical."
function single_linkage(msa::MSA, maxid::Float64)
    abc = msa.abc::Alphabet
    return single_linkage((a, b) -> pairwise_identity(abc, a, b) >= maxid, msa.rows)
end

"""
A rooted binary tree. Node 1 is the root, and children come after their parents. A child `c`
is an internal node if positive, and the leaf `-c` if negative.
"""
struct ClusterTree
    left::Vector{Int}
    right::Vector{Int}
    left_length::Vector{Float64}
    right_length::Vector{Float64}
end

"Cluster by average linkage (UPGMA), given a symmetric matrix of distances, which is overwritten."
function upgma!(D::Matrix{Float64})
    n = size(D, 1)
    tree = ClusterTree(zeros(Int, n - 1), zeros(Int, n - 1), zeros(n - 1), zeros(n - 1))
    height = zeros(n - 1)
    id = collect(-1:-1:-n)
    members = ones(Int, n)
    function exchange!(a, b, N)
        a == b && return
        @inbounds for c in 1:N
            D[c, a], D[c, b] = D[c, b], D[c, a]
        end
        @inbounds for c in 1:N
            D[a, c], D[b, c] = D[b, c], D[a, c]
        end
        id[a], id[b] = id[b], id[a]
        members[a], members[b] = members[b], members[a]
        return nothing
    end
    for N in n:-1:2
        # the closest pair; the first one if there are ties
        dmin, i, j = D[2, 1], 1, 2
        @inbounds for a in 1:N, b in (a + 1):N
            D[b, a] < dmin && ((dmin, i, j) = (D[b, a], a, b))
        end
        node = N - 1
        h = height[node] = dmin / 2.0
        branch(child) = child > 0 ? max(0.0, h - height[child]) : h
        tree.left[node], tree.right[node] = id[i], id[j]
        tree.left_length[node], tree.right_length[node] = branch(id[i]), branch(id[j])
        exchange!(j, N, N)
        exchange!(i, N - 1, N)
        ni, nj = members[N - 1], members[N]
        @inbounds for c in 1:(N - 2)
            D[c, N - 1] = D[N - 1, c] = (ni * D[c, N - 1] + nj * D[c, N]) / Float64(ni + nj)
        end
        members[N - 1] = ni + nj
        id[N - 1] = node
    end
    return tree
end
