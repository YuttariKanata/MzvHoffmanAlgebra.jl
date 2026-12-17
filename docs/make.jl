using Documenter
using MzvHoffmanAlgebra

DocMeta.setdocmeta!(
    MzvHoffmanAlgebra,
    :DocTestSetup,
    :(using MzvHoffmanAlgebra);
    recursive=true,
)

makedocs(;
    modules=[MzvHoffmanAlgebra],
    checkdocs=:exports,
    authors="MzvHoffmanAlgebra.jl contributors",
    sitename="MzvHoffmanAlgebra.jl",
    format=Documenter.HTML(;
        canonical="https://yuttarikanata.github.io/MzvHoffmanAlgebra.jl",
        edit_link="main",
        prettyurls=true,
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "User Guide" => "guide.md",
        "Core Concepts" => "concepts.md",
        "API Reference" => "api.md",
        "Implementation" => [
            "Lecture Notes Coverage" => "implementation/lecture_notes.md",
        ],
        "Research" => [
            "MZV Basis and Relations" => "research/mzv_basis.md",
        ],
        "Development" => [
            "Developer Guide" => "development/developer_guide.md",
            "Architecture" => "development/design.md",
        ],
    ],
)

deploydocs(;
    repo="github.com/YuttariKanata/MzvHoffmanAlgebra.jl",
    devbranch="main",
)
