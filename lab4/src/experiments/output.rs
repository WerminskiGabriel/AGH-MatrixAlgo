use crate::experiments::models::{CaseResult, FullResults};
use faer::Mat;
use std::fs::{self, File};
use std::io::{BufWriter, Write};

pub fn save_results_json(path: &str, results: &FullResults) -> Result<(), Box<dyn std::error::Error>> {
    fs::write(path, serde_json::to_string_pretty(results)?)?;
    Ok(())
}

pub fn save_cases_csv(path: &str, cases: &[CaseResult]) -> Result<(), Box<dyn std::error::Error>> {
    let mut w = BufWriter::new(File::create(path)?);
    writeln!(
        w,
        "k,n,nnz,dense_kb,compress_time_s,a_data_kb,a_cr,a_depth,a_max_rank,decompress_err_fro,svd_calls,svd_repaired,\
matvec_hmat_us,matvec_dense_us,matvec_err_sq_decompressed,matvec_err_sq_original,\
mult_hmat_s,mult_dense_s,h2_data_kb,h2_cr,mult_err_fro_sq,mult_err_rel"
    )?;
    for c in cases {
        writeln!(
            w,
            "{},{},{},{:.2},{:.4},{:.2},{:.3},{},{},{:.3e},{},{},{:.3},{:.3},{:.3e},{:.3e},{:.4},{:.4},{:.2},{:.3},{:.3e},{:.3e}",
            c.k, c.n, c.nnz, c.dense_kb, c.compress_time_s, c.a_tree.data_kb, c.a_tree.compression_ratio,
            c.a_tree.depth, c.a_tree.max_rank, c.decompress_error_fro, c.svd_calls, c.svd_repaired,
            c.matvec_hmat_time_us, c.matvec_dense_time_us, c.matvec_err_sq_decompressed, c.matvec_err_sq_original,
            c.mult_hmat_time_s, c.mult_dense_time_s, c.h2_tree.data_kb, c.h2_tree.compression_ratio,
            c.mult_err_fro_sq, c.mult_err_rel
        )?;
    }
    Ok(())
}

/// Writes the nonzero entries of a matrix as `row,col,value` (0-based), for verification
/// with NumPy and GNU Octave.
pub fn write_coo(path: &str, a: &Mat<f64>) -> Result<(), Box<dyn std::error::Error>> {
    let mut w = BufWriter::new(File::create(path)?);
    for j in 0..a.ncols() {
        for i in 0..a.nrows() {
            let v = a.read(i, j);
            if v != 0.0 {
                writeln!(w, "{},{},{:.17e}", i, j, v)?;
            }
        }
    }
    Ok(())
}

pub fn write_vector(path: &str, v: &[f64]) -> Result<(), Box<dyn std::error::Error>> {
    let mut w = BufWriter::new(File::create(path)?);
    for x in v {
        writeln!(w, "{:.17e}", x)?;
    }
    Ok(())
}
