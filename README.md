# CTMembraneFiltration.jl


<!-- 
For instructions on how to customize this README.template.md and use the centralized workflow,
please see the user guide: https://github.com/orgs/control-toolbox/discussions/67
-->

The CTMembraneFiltration.jl repo is part of the [control-toolbox ecosystem](https://github.com/control-toolbox).

| **Category** | **Badge** |
|:----------------------|:----------|
| **Documentation** | [![Stable Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://remydutto.github.io/CTMembraneFiltration.jl/stable/) [![Dev Docs](https://img.shields.io/badge/docs-dev-8A2BE2.svg)](https://remydutto.github.io/CTMembraneFiltration.jl/dev/) [![Ask DeepWiki](https://img.shields.io/badge/Ask-DeepWiki-blue.svg)](https://deepwiki.com/remydutto/CTMembraneFiltration.jl) |
| **CI / Build** | [![Build Status](https://github.com/remydutto/CTMembraneFiltration.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/remydutto/CTMembraneFiltration.jl/actions/workflows/CI.yml?query=branch%3Amain) |
| **Release / Version** | [![Release](https://img.shields.io/github/v/release/remydutto/CTMembraneFiltration.jl.svg)](https://github.com/remydutto/CTMembraneFiltration.jl/releases) |
| **License** | [![License](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/remydutto/CTMembraneFiltration.jl/blob/main/LICENSE) |
| **Code Style / Quality** | [![Code Style: Blue](https://img.shields.io/badge/code%20style-blue-4495d1.svg)](https://github.com/JuliaDiff/BlueStyle) [![Aqua.jl](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl) |

## About control-toolbox

The **control-toolbox** ecosystem brings together <a href="https://julialang.org" style="display:inline-flex; align-items:center;">
  <img src="https://raw.githubusercontent.com/JuliaLang/julia-logo-graphics/master/images/julia.ico" width="16em" style="margin-right:0.3em;">
  Julia
</a> packages for mathematical control and its applications.  

Three packages cover optimal control together: a modeller, a solver and a collection of problems. They complement each other, and each of them can also be used on its own.

- [OptimalControlModels.jl](https://github.com/control-toolbox/OptimalControlModels.jl) is a modeller: it describes optimal control problems, quantum control included, with a functional API or an abstract syntax close to the mathematics, for any solver or tool.

<p align="right">
  <a href="https://control-toolbox.org/OptimalControlModels.jl">
    <img src="https://img.shields.io/badge/Documentation-OptimalControlModels.jl-blue" alt="Documentation OptimalControlModels.jl">
  </a>
</p>

- [OptimalControl.jl](https://github.com/control-toolbox/OptimalControl.jl) is a solver: it solves optimal control problems defined by ordinary differential equations, by direct and indirect methods, on CPU and GPU.

<p align="right">
  <a href="https://control-toolbox.org/OptimalControl.jl">
    <img src="https://img.shields.io/badge/Documentation-OptimalControl.jl-blue" alt="Documentation OptimalControl.jl">
  </a>
</p>

- [OptimalControlProblems.jl](https://github.com/control-toolbox/OptimalControlProblems.jl) is a collection of optimal control problems, for testing and benchmarking. Each problem is available in one or more modelings (**OptimalControl**, **JuMP**, **ModelingToolkit**), ready to be solved with the solver of your choice.

<p align="right">
  <a href="https://control-toolbox.org/OptimalControlProblems.jl">
    <img src="https://img.shields.io/badge/Documentation-OptimalControlProblems.jl-blue" alt="Documentation OptimalControlProblems.jl">
  </a>
</p>

## Contributing

[issue-url]: https://github.com/remydutto/CTMembraneFiltration.jl/issues
[first-good-issue-url]: https://github.com/remydutto/CTMembraneFiltration.jl/contribute

If you think you found a bug or if you have a feature request / suggestion, feel free to open an [issue][issue-url].  
Before opening a pull request, please start an issue or a discussion on the topic. 

Contributions are welcomed, check out [how to contribute to a Github project](https://docs.github.com/en/get-started/exploring-projects-on-github/contributing-to-a-project). If it is your first contribution, you can also check [this first contribution tutorial](https://github.com/firstcontributions/first-contributions). You can find first good issues (if any 🙂) [here][first-good-issue-url]. You may find other packages to contribute to at the [control-toolbox organization](https://github.com/control-toolbox).

If you want to ask a question, feel free to start a discussion [here](https://github.com/orgs/control-toolbox/discussions). This forum is for general discussion about this repository and the [control-toolbox organization](https://github.com/control-toolbox).

>[!NOTE]
> If you want to add an application or a package to the control-toolbox ecosystem, please follow this [set up tutorial](https://github.com/orgs/control-toolbox/discussions/65).

---

## Developer Resources

The [ct-conventions](https://github.com/control-toolbox/ct-conventions) repository (coding rules, method, plan template) is pinned to a SemVer release tag in `AGENTS.md` ("Pinned version"). Read it from a local clone in `.ct-conventions/`, which git ignores; `AGENTS.md` gives the clone command.

It is not a git submodule: `Pkg.add` on Julia 1.10 fails on a package whose tree contains one (`cannot get submodules without a working tree`). To bump it, change the tag in `AGENTS.md` (the "Pinned version" line and the clone command), then re-clone.
