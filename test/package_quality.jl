using Aqua

# JET loads Revise on recent Julia versions. Polling also works on hosts with
# exhausted file watcher limits.
get!(ENV, "JULIA_REVISE_POLL", "1")
using JET

@testset "Package quality" begin
    Aqua.test_all(Simplicial)
    if isdefined(JET, :JET_AVAILABLE) && !JET.JET_AVAILABLE
        @info "JET analysis unavailable for Julia $VERSION"
        @test_skip JET.JET_AVAILABLE
    else
        JET.test_package(Simplicial; target_modules=(Simplicial,))
    end
end
