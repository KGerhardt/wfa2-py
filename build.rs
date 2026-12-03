// Compiles the vendored WFA2-lib C sources plus a small C shim into a static library.
// No -march=native: wheels must run on any CPU of the target architecture.
// No OpenMP: WFA_PARALLEL stays undefined, so the library is single-threaded and portable.
use std::path::Path;

fn main() {
    let wfa = Path::new("vendor/WFA2-lib");
    let mut build = cc::Build::new();
    build.include(wfa).opt_level(3).warnings(false).flag_if_supported("-std=gnu11");

    for dir in ["alignment", "system", "utils", "wavefront"] {
        let mut files: Vec<_> = std::fs::read_dir(wfa.join(dir))
            .unwrap_or_else(|e| panic!("reading {dir}: {e}"))
            .map(|e| e.unwrap().path())
            .filter(|p| p.extension().map_or(false, |x| x == "c"))
            .collect();
        files.sort();
        for f in files {
            build.file(f);
        }
    }
    build.file("src/shim.c");
    build.compile("wfa2");

    println!("cargo:rerun-if-changed=src/shim.c");
    println!("cargo:rerun-if-changed=vendor/WFA2-lib");
}
