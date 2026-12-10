use crate::experiments::models::{CaseResult, FullResults, NodeStats, Params};
use crate::experiments::output::{save_cases_csv, save_results_json, write_coo, write_vector};
use crate::matrix::{count_nonzeros, generate_grid_matrix, grid_size, random_vector};
use crate::svd::{frobenius_error, svd_counters};
use crate::tree::{
    create_tree, decompress_hmatrix, dense_matvec, hmatrix_matvec, hmatrix_mult, HNode, TruncParams,
};
use crate::visual::draw_hmatrix_structure;
use faer::Mat;
use std::fs;
use std::time::Instant;

pub const PARAMS: Params = Params {
    rank: 4,
    delta: 1e-10,
    arith_max_rank: 8,
    arith_delta: 1e-10,
    matrix_seed: 2026,
    vector_seed: 7,
};

const KS: [u32; 3] = [2, 3, 4];

fn node_stats(tree: &HNode, dense_floats: usize) -> NodeStats {
    let (zero_leaves, rank_leaves, internal) = tree.node_counts();
    let stored = tree.stored_floats();
    NodeStats {
        zero_leaves,
        rank_leaves,
        internal,
        depth: tree.depth(),
        max_rank: max_rank(tree),
        stored_floats: stored,
        compression_ratio: dense_floats as f64 / stored.max(1) as f64,
        data_kb: tree.memory_bytes() as f64 / 1024.0,
    }
}

fn max_rank(node: &HNode) -> usize {
    use crate::tree::HNodeKind;
    match &node.kind {
        HNodeKind::Zero => 0,
        HNodeKind::Leaf { rank, .. } => *rank,
        HNodeKind::Internal { children } => children.iter().map(max_rank).max().unwrap_or(0),
    }
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

/// Average time of one call of `f` in seconds: calls are repeated until at least
/// `min_total` seconds pass, the median of `rounds` such measurements is returned.
fn bench<F: FnMut()>(mut f: F, min_total: f64, rounds: usize) -> f64 {
    let mut times = Vec::new();
    for _ in 0..rounds {
        let mut calls = 0u64;
        let t0 = Instant::now();
        while t0.elapsed().as_secs_f64() < min_total || calls == 0 {
            f();
            calls += 1;
        }
        times.push(t0.elapsed().as_secs_f64() / calls as f64);
    }
    median(times)
}

fn sum_sq_diff(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum()
}

fn run_case(k: u32, export: bool) -> Result<CaseResult, Box<dyn std::error::Error>> {
    let n = grid_size(k);
    let dense_floats = n * n;
    println!("--- k = {k}: matrix {n} x {n}");

    let (calls0, repaired0) = svd_counters();
    let a = generate_grid_matrix(k, PARAMS.matrix_seed);
    let nnz = count_nonzeros(&a);

    // compression (CreateTree from lab 3)
    let mut compress_flops = 0u64;
    let t0 = Instant::now();
    let tree = create_tree(&a, 0, n, 0, n, PARAMS.rank, PARAMS.delta, &mut compress_flops);
    let compress_time_s = t0.elapsed().as_secs_f64();
    let a_tree = node_stats(&tree, dense_floats);
    println!(
        "compression: {:.2} s, CR = {:.1}, depth = {}, leaves = {} (+{} zero)",
        compress_time_s, a_tree.compression_ratio, a_tree.depth, a_tree.rank_leaves, a_tree.zero_leaves
    );

    // decompression and its error
    let mut a_dec = Mat::<f64>::zeros(n, n);
    let mut dflops = 0u64;
    decompress_hmatrix(&tree, &mut a_dec, &mut dflops);
    let (decompress_error_fro, _, _) = frobenius_error(&a, &a_dec);

    // matrix-vector product
    let x = random_vector(n, PARAMS.vector_seed);
    let mut y_h = vec![0.0; n];
    let mut matvec_flops = 0u64;
    hmatrix_matvec(&tree, &x, &mut y_h, &mut matvec_flops);
    let mut y_dec = vec![0.0; n];
    dense_matvec(&a_dec, &x, &mut y_dec);
    let mut y_orig = vec![0.0; n];
    dense_matvec(&a, &x, &mut y_orig);
    let matvec_err_sq_decompressed = sum_sq_diff(&y_dec, &y_h);
    let matvec_err_sq_original = sum_sq_diff(&y_orig, &y_h);

    let mut y_tmp = vec![0.0; n];
    let matvec_hmat_time_us = bench(
        || {
            y_tmp.fill(0.0);
            let mut f = 0u64;
            hmatrix_matvec(&tree, &x, &mut y_tmp, &mut f);
        },
        0.2,
        5,
    ) * 1e6;
    let mut y_d = vec![0.0; n];
    let matvec_dense_time_us = bench(|| dense_matvec(&a, &x, &mut y_d), 0.2, 5) * 1e6;
    println!(
        "matvec: H {:.1} us, dense {:.1} us, err^2 vs decompressed = {:.2e}, vs original = {:.2e}",
        matvec_hmat_time_us, matvec_dense_time_us, matvec_err_sq_decompressed, matvec_err_sq_original
    );

    // matrix times itself
    let trunc = TruncParams { max_rank: PARAMS.arith_max_rank, delta: PARAMS.arith_delta };
    let extra_rounds = if k <= 3 { 2 } else { 0 };

    let t0 = Instant::now();
    let h2 = hmatrix_mult(&tree, &tree, trunc);
    let mut h2_times = vec![t0.elapsed().as_secs_f64()];
    let (calls1, repaired1) = svd_counters();
    let (svd_calls, svd_repaired) = (calls1 - calls0, repaired1 - repaired0);
    println!("SVD calls: {svd_calls}, repaired (transposed): {svd_repaired}");
    for _ in 0..extra_rounds {
        let t = Instant::now();
        let _ = hmatrix_mult(&tree, &tree, trunc);
        h2_times.push(t.elapsed().as_secs_f64());
    }
    let mult_hmat_time_s = median(h2_times);
    let h2_tree = node_stats(&h2, dense_floats);

    let t0 = Instant::now();
    let a2 = &a * &a;
    let mut a2_times = vec![t0.elapsed().as_secs_f64()];
    for _ in 0..extra_rounds {
        let t = Instant::now();
        let _ = &a * &a;
        a2_times.push(t.elapsed().as_secs_f64());
    }
    let mult_dense_time_s = median(a2_times);

    let mut h2_dec = Mat::<f64>::zeros(n, n);
    decompress_hmatrix(&h2, &mut h2_dec, &mut dflops);
    let (diff_fro, a2_fro, mult_err_rel) = frobenius_error(&a2, &h2_dec);
    let mult_err_fro_sq = diff_fro * diff_fro;
    println!(
        "H*H: {:.3} s (dense {:.3} s), CR(H^2) = {:.1}, max rank = {}, ||A^2 - H^2||_F^2 = {:.2e} (||A^2||_F = {:.2e})",
        mult_hmat_time_s, mult_dense_time_s, h2_tree.compression_ratio, h2_tree.max_rank, mult_err_fro_sq, a2_fro
    );

    // drawings
    let img_size = if k == 4 { 1024 } else { 768 };
    draw_hmatrix_structure(&tree, n, n, img_size, &format!("typst/imgs/grid_k{k}_A.png"))?;
    draw_hmatrix_structure(&h2, n, n, img_size, &format!("typst/imgs/grid_k{k}_A2.png"))?;

    if export {
        let dir = "results/verify";
        write_coo(&format!("{dir}/k{k}_A.csv"), &a)?;
        write_coo(&format!("{dir}/k{k}_H2.csv"), &h2_dec)?;
        write_vector(&format!("{dir}/k{k}_x.csv"), &x)?;
        write_vector(&format!("{dir}/k{k}_Hx.csv"), &y_h)?;
    }

    Ok(CaseResult {
        k,
        grid_side: 1 << k,
        n,
        nnz,
        dense_kb: (dense_floats * 8) as f64 / 1024.0,
        compress_time_s,
        compress_flops,
        a_tree,
        decompress_error_fro,
        svd_calls,
        svd_repaired,
        matvec_hmat_time_us,
        matvec_dense_time_us,
        matvec_flops,
        matvec_err_sq_decompressed,
        matvec_err_sq_original,
        mult_hmat_time_s,
        mult_dense_time_s,
        h2_tree,
        mult_err_fro_sq,
        mult_err_rel,
    })
}

pub fn run_all_experiments(export: bool) -> Result<(), Box<dyn std::error::Error>> {
    fs::create_dir_all("results/verify")?;
    fs::create_dir_all("typst/imgs")?;

    let mut cases = Vec::new();
    for k in KS {
        cases.push(run_case(k, export)?);
    }
    let results = FullResults { params: PARAMS, cases };
    save_results_json("results/results.json", &results)?;
    save_cases_csv("results/cases.csv", &results.cases)?;
    println!("Saved results/results.json and results/cases.csv");
    Ok(())
}
