use serde::{Deserialize, Serialize};

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct Params {
    /// Maximal leaf rank in the compression (CreateTree).
    pub rank: usize,
    /// Admissibility threshold of the compression.
    pub delta: f64,
    /// Maximal leaf rank after additions and multiplications.
    pub arith_max_rank: usize,
    /// Truncation threshold after additions and multiplications.
    pub arith_delta: f64,
    pub matrix_seed: u64,
    pub vector_seed: u64,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct NodeStats {
    pub zero_leaves: usize,
    pub rank_leaves: usize,
    pub internal: usize,
    pub depth: usize,
    pub max_rank: usize,
    pub stored_floats: usize,
    pub compression_ratio: f64,
    pub data_kb: f64,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct CaseResult {
    pub k: u32,
    pub grid_side: usize,
    /// Matrix size N = 2^(3k).
    pub n: usize,
    pub nnz: usize,
    pub dense_kb: f64,

    pub compress_time_s: f64,
    pub compress_flops: u64,
    pub a_tree: NodeStats,
    /// ||A - decompress(H)||_F
    pub decompress_error_fro: f64,
    /// SVDs computed in the whole case (compression and products)
    pub svd_calls: usize,
    /// SVDs for which the first result of `faer` was inconsistent and the transposed matrix was used
    pub svd_repaired: usize,

    pub matvec_hmat_time_us: f64,
    pub matvec_dense_time_us: f64,
    pub matvec_flops: u64,
    /// sum_i (A~ x - H x)_i^2, A~ = decompressed H
    pub matvec_err_sq_decompressed: f64,
    /// sum_i (A x - H x)_i^2, A = original matrix
    pub matvec_err_sq_original: f64,

    pub mult_hmat_time_s: f64,
    pub mult_dense_time_s: f64,
    pub h2_tree: NodeStats,
    /// ||A^2 - H^2||_F^2, A^2 computed densely
    pub mult_err_fro_sq: f64,
    /// ||A^2 - H^2||_F / ||A^2||_F
    pub mult_err_rel: f64,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct FullResults {
    pub params: Params,
    pub cases: Vec<CaseResult>,
}
