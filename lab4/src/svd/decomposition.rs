use faer::Mat;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Estimates FLOPs count for thin SVD of m x n matrix (Golub-Van Loan: 4*m^2*n + 8*m*n^2 + 9*n^3)
pub fn estimate_svd_flops(m: usize, n: usize) -> u64 {
    let (dim_max, dim_min) = if m >= n {
        (m as u64, n as u64)
    } else {
        (n as u64, m as u64)
    };
    4 * dim_max * dim_max * dim_min
        + 8 * dim_max * dim_min * dim_min
        + 9 * dim_min * dim_min * dim_min
}

/// Thin SVD: A = U diag(s) V^T, U is m x p, V is n x p, p = min(m, n).
pub struct Svd {
    pub u: Mat<f64>,
    pub s: Vec<f64>,
    pub v: Mat<f64>,
}

static SVD_CALLS: AtomicUsize = AtomicUsize::new(0);
static SVD_REPAIRED: AtomicUsize = AtomicUsize::new(0);

/// (number of SVDs computed, number of SVDs for which the first attempt was wrong).
pub fn svd_counters() -> (usize, usize) {
    (SVD_CALLS.load(Ordering::Relaxed), SVD_REPAIRED.load(Ordering::Relaxed))
}

fn from_faer(a: &Mat<f64>) -> Svd {
    let svd = a.thin_svd();
    let s_diag = svd.s_diagonal();
    Svd {
        u: svd.u().to_owned(),
        s: (0..s_diag.nrows()).map(|i| s_diag.read(i)).collect(),
        v: svd.v().to_owned(),
    }
}

/// Squared Frobenius norm of A - U diag(s) V^T.
fn residual_sq(a: &Mat<f64>, svd: &Svd) -> f64 {
    let us = Mat::from_fn(svd.u.nrows(), svd.s.len(), |i, p| svd.u.read(i, p) * svd.s[p]);
    let diff = a - &us * svd.v.transpose();
    let mut sum = 0.0;
    for j in 0..diff.ncols() {
        for i in 0..diff.nrows() {
            sum += diff.read(i, j) * diff.read(i, j);
        }
    }
    sum
}

fn is_consistent(a: &Mat<f64>, svd: &Svd) -> bool {
    let mut norm_sq = 0.0;
    for j in 0..a.ncols() {
        for i in 0..a.nrows() {
            norm_sq += a.read(i, j) * a.read(i, j);
        }
    }
    residual_sq(a, svd) <= 1e-20 * norm_sq.max(1e-300)
}

/// Thin SVD with a check of the result. For some matrices with entire zero rows or
/// columns (e.g. blocks of a sparse matrix) `faer` 0.19 returns correct singular values,
/// but singular vectors that do not reproduce the matrix. In that case the SVD of the
/// transposed matrix is used (A^T = U' S V'^T gives A = V' S U'^T).
pub fn robust_thin_svd(a: &Mat<f64>) -> Svd {
    SVD_CALLS.fetch_add(1, Ordering::Relaxed);
    let first = from_faer(a);
    if is_consistent(a, &first) {
        return first;
    }
    SVD_REPAIRED.fetch_add(1, Ordering::Relaxed);
    let t = from_faer(&a.transpose().to_owned());
    let swapped = Svd { u: t.v, s: t.s, v: t.u };
    assert!(is_consistent(a, &swapped), "SVD of a {}x{} block is inconsistent", a.nrows(), a.ncols());
    swapped
}
