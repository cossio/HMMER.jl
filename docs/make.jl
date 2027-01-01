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
        "Tutorial" => "literate/tutorial.md",
        "Reference" => "reference.md",
    ],
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://cossio.github.io/HMMER.jl/stable/",
    ),
)

# Two builds that deploy at the same time (e.g. of `main` and of a pull request) push to the same
# branch, and GitHub rejects the second. Trying again starts from the updated branch.
retry(Documenter.deploydocs; delays = (5, 15, 30))(
    repo = "github.com/cossio/HMMER.jl.git",
    devbranch = "main",
    push_preview = true,
)
