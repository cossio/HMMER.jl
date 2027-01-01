# Sharing work among threads.

"""
Call `f(state, i)` for `i` from 1 to `n` on several threads, each with its own `state`. If
some calls fail, throws the exception of the first one. `finish` is called with each `state`.
"""
function parallel_foreach(f, state, n::Int, threads::Integer; finish = identity)
    next = Threads.Atomic{Int}(1)
    failure = Threads.Atomic{Int}(n + 1)
    exceptions = Dict{Int, Any}()
    guard = ReentrantLock()
    function worker()
        s = state()
        while (i = Threads.atomic_add!(next, 1)) <= n && i < failure[]
            try
                f(s, i)
            catch e
                Threads.atomic_min!(failure, i)
                @lock guard exceptions[i] = e
            end
        end
        return finish(s)
    end
    if min(threads, n) <= 1
        worker()
    else
        foreach(wait, [Threads.@spawn(worker()) for _ in 1:min(threads, n)])
    end
    failure[] <= n && throw(exceptions[failure[]])
    return nothing
end

"""
Like `map(x -> f(s, x), items)` on several threads, where `s` is the `state()` of each thread.
Without `state`, the function is called as `f(x)`.
"""
function parallel_map(f, state, items, threads::Integer; finish = identity)
    results = Vector{Any}(undef, length(items))
    parallel_foreach(state, length(items), threads; finish) do s, i
        results[i] = f(s, items[i])
    end
    return map(identity, results) # which has the actual type of the elements
end
parallel_map(f, items, threads::Integer) = parallel_map((_, x) -> f(x), Returns(nothing), items, threads)
