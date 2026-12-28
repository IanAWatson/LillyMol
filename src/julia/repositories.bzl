"""Optional Julia runtime: configured only when a Julia target is requested."""

def _julia_runtime_impl(ctx):
    julia_prefix = ctx.os.environ.get("LILLYMOL_JULIA_PREFIX")
    cxxwrap_prefix = ctx.os.environ.get("LILLYMOL_CXXWRAP_PREFIX")
    if not julia_prefix or not cxxwrap_prefix:
        fail("Run julia/build_julia.sh to configure the optional Julia runtime")
    ctx.symlink(julia_prefix + "/include/julia", "julia_headers")
    ctx.symlink(cxxwrap_prefix + "/include/jlcxx", "jlcxx")
    suffix = ".dylib" if ctx.os.name == "mac os x" else ".so"
    ctx.symlink(julia_prefix + "/lib/libjulia" + suffix, "libjulia" + suffix)
    ctx.symlink(cxxwrap_prefix + "/lib/libcxxwrap_julia" + suffix, "libcxxwrap_julia" + suffix)
    ctx.file("BUILD.bazel", '''
load("@rules_cc//cc:defs.bzl", "cc_library")
cc_library(
    name = "runtime",
    srcs = ["libjulia%s", "libcxxwrap_julia%s"],
    hdrs = glob(["julia_headers/**", "jlcxx/**"]),
    includes = [".", "julia_headers"],
    linkopts = ["-Wl,-rpath,%s/lib", "-Wl,-rpath,%s/lib"],
    visibility = ["//visibility:public"],
)
''' % (suffix, suffix, julia_prefix, cxxwrap_prefix))

julia_runtime = repository_rule(
    implementation = _julia_runtime_impl,
    environ = ["LILLYMOL_JULIA_PREFIX", "LILLYMOL_CXXWRAP_PREFIX"],
    local = True,
)
