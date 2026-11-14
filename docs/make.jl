using Documenter
using Dada2

DocMeta.setdocmeta!(Dada2, :DocTestSetup, :(using Dada2); recursive=true)

makedocs(;
    modules=[Dada2],
    sitename="Dada2.jl",
    authors="Alex Laini",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://alexology.github.io/Dada2.jl",
        edit_link="main",
        size_threshold_warn=150 * 2^10,
    ),
    pages=[
        "Home" => "index.md",
        "Fidelity to DADA2 R" => "r-parity.md",
        "Real data example" => "real-data-example.md",
        "History (0.2–0.3)" => [
            "Error learning" => "error-learning.md",
            "Local checks" => "validation.md",
            "Scientific validation" => "scientific-validation.md",
            "Validation protocol" => "scientific-protocol.md",
            "Mock timing" => "mock-timing.md",
            "Release 0.2.0" => "release-0.2.0.md",
            "Release 0.2.1" => "release-0.2.1.md",
        ],
        "API" => "api.md",
    ],
    checkdocs=:exports,
)

deploydocs(; repo="github.com/alexology/Dada2.jl", devbranch="main")
