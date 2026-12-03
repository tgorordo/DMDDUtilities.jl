default:
    just --list

format:
    julia --color=yes --project=test -e 'using JuliaFormatter; format(["src", "test"])'

aqua:
    julia --color=yes --project=test test/runaqua.jl

test:
    julia --color=yes -t auto --project -e 'using Pkg; Pkg.test(; julia_args = `-t auto`)'

bench:
    julia --color=yes -t auto --project=test -e 'include("test/runbench.jl"); runbench()'

clean:
    rm -rf .direnv Manifest.toml
