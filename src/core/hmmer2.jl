# The ASCII format of HMMER2, which has scores in units of 1/1000 bit instead of probabilities.

"Write a score, or `*` for a probability of zero. `null` is the probability it is relative to."
function write_hmmer2_score(io::IO, p::Real, null::Real=1)
    p, null = Float32(p), Float32(null)
    p == 0 && return write(io, "      *")
    score = null == 1 && p == 1 ? 0 : floor(Int, 0.5 + 1442.695 * log(Float64(p / null)))
    digits = abs(score)
    width = ndigits(digits) + (score < 0)
    foreach(_ -> write(io, UInt8(' ')), 1:max(1, 7 - width))
    score < 0 && write(io, UInt8('-'))
    unit = 10^(ndigits(digits) - 1)
    while unit > 0
        digit, digits = divrem(digits, unit)
        write(io, UInt8('0') + digit % UInt8)
        unit ÷= 10
    end
    return nothing
end

function write_hmmer2(file::IO, hmm::ProfileHMM)
    io = IOBuffer()
    abc, M, t = hmm.abc, hmm.M, hmm.transitions
    K = abc.K
    f = Background(abc).f
    yesno(x) = isnothing(x) ? "no" : "yes"
    score(p, null=1) = write_hmmer2_score(io, p, null)
    println(io, "HMMER2.0  [converted from ", HMMER_VERSION, "]")
    println(io, "NAME  ", hmm.name)
    isnothing(hmm.acc) || println(io, "ACC   ", hmm.acc)
    isnothing(hmm.desc) || println(io, "DESC  ", hmm.desc)
    println(io, "LENG  ", M)
    println(io, "ALPH  ", isnucleic(abc) ? "Nucleic" : "Amino")
    println(io, "RF    ", yesno(hmm.rf))
    println(io, "CS    ", yesno(hmm.cs))
    println(io, "MAP   ", yesno(hmm.map))
    isnothing(hmm.comlog) || foreach(line -> println(io, "COM    ", line), eachsplit(hmm.comlog, '\n'))
    hmm.nseq == -1 || println(io, "NSEQ  ", hmm.nseq)
    isnothing(hmm.date) || println(io, "DATE  ", hmm.date)
    for (tag, cutoff) in (("GA", hmm.ga), ("TC", hmm.tc), ("NC", hmm.nc))
        isnothing(cutoff) || @printf(io, "%s    %.1f %.1f\n", tag, cutoff...)
    end
    L = isnucleic(abc) ? 1000 : 350
    move, loop = 1 / (L + 1), L / (L + 1)
    print(io, "XT     ")
    foreach(score, (move, loop, 0.5, 0.5, move, loop, move, loop))
    print(io, "\nNULT   ")
    foreach(score, (loop, move))
    print(io, "\nNULE   ")
    foreach(p -> score(p, 1 / K), f)
    print(io, "\nHMM      ")
    foreach(x -> print(io, "  ", Char(symbol(abc, x)), "    "), 0:(K - 1))
    print(io, "\n         m->m   m->i   m->d   i->m   i->i   d->m   d->d   b->m   m->e\n      ")
    score(1.0 - t[MD, 1])
    print(io, "      *")
    score(t[MD, 1])
    println(io)
    for k in 1:M
        last = k == M
        print(io, ' ', lpad(k, 5), ' ')
        for x in 1:K
            write_hmmer2_score(io, hmm.match[x, k + 1], f[x])
        end
        isnothing(hmm.map) || print(io, ' ', lpad(hmm.map[k], 5))
        print(io, "\n     ", isnothing(hmm.rf) ? '-' : Char(hmm.rf[k]), ' ')
        for x in 1:K
            write_hmmer2_score(io, last ? 0f0 : hmm.insert[x, k + 1], f[x])
        end
        print(io, "\n     ", isnothing(hmm.cs) ? '-' : Char(hmm.cs[k]), ' ')
        for row in 1:7
            write_hmmer2_score(io, last ? 0f0 : t[row, k + 1])
        end
        score(k == 1 ? t[MM, 1] : 0)
        score(last ? 1 : 0)
        println(io)
    end
    println(io, "//")
    write(file, take!(io))
    return nothing
end

"Read a probability, saved as a score relative to `null`."
function read_hmmer2_score!(r::HMMReader, null::Float32)
    tok = require_token!(r, "probability field")
    startswith(tok, '*') && return 0f0
    score = tryparse(Int, tok)
    isnothing(score) && format_error(r, "invalid probability field: ", tok)
    return Float32(null * exp(score * 0.00069314718))
end

"""
Read a HMMER2 model, after its first line. HMMER2 models have no insertions before the first
match state, and their E-value parameters don't apply to HMMER3, so they are calibrated anew.
"""
function read_hmmer2!(r::HMMReader)
    header = ProfileHMM(0, AMINO)
    abc = nothing
    M = 0
    null = Float32[]
    flags = Dict{String,Bool}()
    cutoffs = Dict{String,NTuple{2,Float32}}()
    while true
        require_line!(r)
        tag = next_token!(r)
        if tag == "NAME"
            header.name = require_token!(r, "name")
        elseif tag == "ACC"
            header.acc = require_token!(r, "accession")
        elseif tag == "DESC"
            header.desc = rest_of_line!(r)
        elseif tag == "LENG"
            M = require_number!(Int, r, "model length")
            M > 0 || format_error(r, "invalid model length ", M)
        elseif tag == "ALPH"
            name = lowercase(require_token!(r, "alphabet"))
            abc = name == "nucleic" ? DNA : name == "amino" ? AMINO : format_error(r, "unsupported alphabet ", name)
            check_alphabet!(r, abc)
        elseif tag in ("RF", "CS", "MAP")
            flags[tag] = read_flag!(r, tag)
        elseif tag == "DATE"
            header.date = rest_of_line!(r)
        elseif tag == "COM"
            log_command!(header, rest_of_line!(r))
        elseif tag == "NSEQ"
            header.nseq = require_number!(Int, r, "number of sequences")
        elseif tag in ("GA", "TC", "NC")
            cutoffs[tag] = (require_number!(Float64, r, "score threshold"), require_number!(Float64, r, "score threshold"))
        elseif tag == "NULE"
            isnothing(abc) && format_error(r, "ALPH must precede NULE in HMMER2 save files")
            null = [read_hmmer2_score!(r, Float32(1 / abc.K)) for _ in 1:(abc.K)]
        elseif tag == "HMM"
            break
        end
    end
    isempty(header.name) && format_error(r, "no NAME found for HMM")
    M > 0 || format_error(r, "no LENG found for HMM")
    isnothing(abc) && format_error(r, "no ALPH found for HMM")
    isempty(null) && format_error(r, "no NULE found for HMM")

    hmm = ProfileHMM(M, abc)
    for field in (:name, :acc, :desc, :date, :comlog, :nseq)
        setfield!(hmm, field, getfield(header, field))
    end
    hmm.ga = get(cutoffs, "GA", nothing)
    hmm.tc = get(cutoffs, "TC", nothing)
    hmm.nc = get(cutoffs, "NC", nothing)
    blank() = fill(UInt8('-'), M)
    get(flags, "RF", false) && (hmm.rf = blank())
    get(flags, "CS", false) && (hmm.cs = blank())
    get(flags, "MAP", false) && (hmm.map = zeros(Int, M))

    bg = Background(abc)
    t = hmm.transitions
    hmm.insert .= bg.f
    require_line!(r) # column headings of the transitions
    require_line!(r)
    entry = [read_hmmer2_score!(r, 1f0) for _ in 1:3]
    t[:, 1] = [entry[1], 0, entry[3], 1, 0, 1, 0]
    for k in 1:M
        require_line!(r)
        tok = require_token!(r, "node number")
        tok == string(k) || format_error(r, "expected match line to start with $k (of $M); saw ", tok)
        for x in 1:(abc.K)
            hmm.match[x, k + 1] = read_hmmer2_score!(r, null[x])
        end
        isnothing(hmm.map) || (hmm.map[k] = require_number!(Int, r, "MAP field"))
        require_line!(r)
        read_annotation!(r, hmm.rf, k, "RF")
        require_line!(r)
        read_annotation!(r, hmm.cs, k, "CS")
        k < M || break
        for row in 1:7
            t[row, k + 1] = read_hmmer2_score!(r, 1f0)
        end
    end
    t[:, M + 1] = [1, 0, 0, 1, 0, 1, 0]
    require_line!(r)
    next_token!(r) == "//" || format_error(r, "missing trailing //")
    for k in 1:(M + 1)
        foreach(normalize!, (view(hmm.match, :, k), view(hmm.insert, :, k), view(t, MM:MD, k), view(t, IM:II, k), view(t, DM:DD, k)))
    end
    hmm.match[:, 1] .= 0
    hmm.match[1, 1] = 1
    set_consensus!(hmm)
    return calibrate!(hmm, bg)
end
