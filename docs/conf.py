"""Build the research monograph as a LaTeX book."""


project = "Asymptotic Risk of Bézier Skeleton Fitting"
author = "PyTorch-BSF contributors"
extensions = ["sphinx.ext.doctest", "sphinx_proof", "sphinxcontrib.bibtex"]
bibtex_bibfiles = ["refs.bib"]

latex_engine = "xelatex"
latex_domain_indices = False
latex_toplevel_sectioning = "part"
latex_documents = [
    ("index", "asymptotic-risk.tex", project, author, "manual"),
]
latex_elements = {
    "papersize": "a4paper",
    "pointsize": "10pt",
    "extraclassoptions": "openany",
    "sphinxsetup": "hmargin={20mm,20mm}",
    "preamble": r"""
\usepackage{mathrsfs}
\setcounter{tocdepth}{1}
\setlength{\emergencystretch}{2em}
\allowdisplaybreaks[2]
""",
}
numfig = True
math_numfig = True
