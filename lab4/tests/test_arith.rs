use faer::Mat;
use hmatrix_grid::*;

const RANK: usize = 4;
const DELTA: f64 = 1e-10;
const TRUNC: TruncParams = TruncParams { max_rank: 8, delta: 1e-10 };

fn compress(a: &Mat<f64>) -> HNode {
    let n = a.nrows();
    let mut flops = 0u64;
    create_tree(a, 0, n, 0, n, RANK, DELTA, &mut flops)
}

fn decompress(t: &HNode) -> Mat<f64> {
    let mut out = Mat::zeros(t.nrows(), t.ncols());
    let mut flops = 0u64;
    decompress_hmatrix(t, &mut out, &mut flops);
    out
}

#[test]
fn svd_wrapper_reproduces_blocks_of_the_grid_matrix() {
    // blocks with entire zero rows used to give inconsistent singular vectors in faer 0.19
    let a = generate_grid_matrix(2, 2026);
    for (r0, c0) in [(8, 0), (8, 16), (24, 0), (40, 48)] {
        let b = Mat::from_fn(8, 8, |i, j| a.read(r0 + i, c0 + j));
        let svd = robust_thin_svd(&b);
        let us = Mat::from_fn(8, 8, |i, p| svd.u.read(i, p) * svd.s[p]);
        let rec = &us * svd.v.transpose();
        let (diff, _, _) = frobenius_error(&b, &rec);
        assert!(diff < 1e-12, "block ({r0}, {c0}): {diff}");
    }
}

#[test]
fn compression_of_grid_matrix_is_lossless_up_to_rounding() {
    for k in [2u32, 3] {
        let a = generate_grid_matrix(k, 11);
        let tree = compress(&a);
        let (diff, _, rel) = frobenius_error(&a, &decompress(&tree));
        assert!(diff < 1e-10 && rel < 1e-12, "k = {k}: {diff}, {rel}");
    }
}

#[test]
fn matvec_matches_decompressed_matrix() {
    let a = generate_grid_matrix(3, 3);
    let tree = compress(&a);
    let dec = decompress(&tree);
    let x = random_vector(a.nrows(), 9);

    let mut y_h = vec![0.0; a.nrows()];
    let mut flops = 0u64;
    hmatrix_matvec(&tree, &x, &mut y_h, &mut flops);
    let mut y_d = vec![0.0; a.nrows()];
    dense_matvec(&dec, &x, &mut y_d);
    let err: f64 = y_h.iter().zip(&y_d).map(|(p, q)| (p - q) * (p - q)).sum();
    assert!(err < 1e-20, "{err}");
}

#[test]
fn addition_of_compressed_matrices() {
    let a = generate_grid_matrix(2, 4);
    let b = generate_grid_matrix(2, 5);
    let sum = hmatrix_add(&compress(&a), &compress(&b), TRUNC);
    let expected = Mat::from_fn(a.nrows(), a.ncols(), |i, j| a.read(i, j) + b.read(i, j));
    let (diff, _, _) = frobenius_error(&expected, &decompress(&sum));
    assert!(diff < 1e-9, "{diff}");
}

#[test]
fn product_of_compressed_matrices() {
    for k in [2u32, 3] {
        let a = generate_grid_matrix(k, 6);
        let tree = compress(&a);
        let h2 = hmatrix_mult(&tree, &tree, TRUNC);
        let a2 = &a * &a;
        let (diff, _, rel) = frobenius_error(&a2, &decompress(&h2));
        assert!(rel < 1e-12, "k = {k}: {diff}, {rel}");
    }
}

#[test]
fn product_of_zero_and_leaf_is_zero() {
    let zero = HNode::zero(0, 4, 0, 4);
    let a = Mat::from_fn(4, 4, |i, j| (i + j + 1) as f64);
    let tree = compress(&a);
    let p = hmatrix_mult(&zero, &tree, TRUNC);
    assert!(matches!(p.kind, HNodeKind::Zero));
}
