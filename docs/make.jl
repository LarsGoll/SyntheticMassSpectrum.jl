using Documenter
using SyntheticMassSpectrum

DocMeta.setdocmeta!(
    SyntheticMassSpectrum,
    :DocTestSetup,
    :(using SyntheticMassSpectrum);
    recursive = true
)

makedocs(;
    sitename = "SyntheticMassSpectrum",
    root = @__DIR__,
    source = "src",
    build = "build",
    modules = [SyntheticMassSpectrum],
    format = Documenter.HTML(
        edit_link = nothing,
        prettyurls = false
    ),
    remotes = nothing,
    pages = [
        "Home" => "index.md"
    ]
)