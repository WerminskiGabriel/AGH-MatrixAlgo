use hmatrix_grid::experiments::run_all_experiments;
use std::env;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let export = !env::args().any(|a| a == "--no-export");
    println!("H-matrix of a 3D hexahedral grid: compression, matrix-vector and matrix-matrix products");
    run_all_experiments(export)?;
    println!("All experiments finished successfully.");
    Ok(())
}
