import Documenter
import Literate
import HMMER

# Run Literate.jl over the tutorial sources, generating Markdown files next to
# them. The generated `.md` files are git-ignored (see `.gitignore`).
const literate_dir = joinpath(@__DIR__, "src", "literate")
for file in readdir(literate_dir; join = true)
    if endswith(file, ".jl")
        Literate.markdown(file, literate_dir; documenter = true)
    end
end

Documenter.makedocs(
    modules = [HMMER],
    checkdocs = :public,
    sitename = "HMMER.jl",
    authors = "Jorge Fernandez-de-Cossio-Diaz",
    repo = Documenter.Remotes.GitHub("cossio", "HMMER.jl"),
    pages = [
        "Home" => "index.md",
        "Introduction" => "introduction.md",
        "Tutorials" => [
            "Getting started" => "literate/tutorial.md",
            "Searching with a profile" => "literate/profile_search.md",
            "Searching with a sequence" => "literate/sequence_search.md",
            "Annotating domains" => "literate/profile_database.md",
            "Aligning sequences" => "literate/alignment.md",
            "Searching DNA" => "literate/dna.md",
            "Working with profiles" => "literate/profiles.md",
        ],
        "Manual" => [
            "From the command line to Julia" => "programs.md",
            "Building profiles" => "building.md",
            "The search pipeline" => "pipeline.md",
            "Output tables" => "tables.md",
            "File formats" => "formats.md",
            "Large searches" => "large.md",
        ],
        "Glossary" => "glossary.md",
        "Reference" => "reference.md",
    ],
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://cossio.github.io/HMMER.jl/stable/",
    ),
)

Documenter.deploydocs(
    repo = "github.com/cossio/HMMER.jl.git",
    devbranch = "main",
    push_preview = true,
)
