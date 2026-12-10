use crate::tree::node::{HNode, HNodeKind};
use crate::svd::robust_thin_svd;
use faer::Mat;

/// Parameters of the truncation performed after every arithmetic operation.
#[derive(Clone, Copy, Debug)]
pub struct TruncParams {
    /// Maximal rank of a leaf produced by the arithmetic.
    pub max_rank: usize,
    /// Singular values below this threshold are dropped.
    pub delta: f64,
}

fn mat_from_rows(data: &[f64], rows: usize, cols: usize) -> Mat<f64> {
    Mat::from_fn(rows, cols, |i, j| data[i * cols + j])
}

/// Splits a leaf into four leaves: U = [U'; U''] by rows, V = [V' V''] by columns.
pub fn split_leaf(node: &HNode) -> [HNode; 4] {
    let HNodeKind::Leaf { rank, singular_values, u, v } = &node.kind else {
        panic!("split_leaf expects a leaf");
    };
    let (m, n, k) = (node.nrows(), node.ncols(), *rank);
    let (hm, hn) = (m / 2, n / 2);

    let part = |r0: usize, r1: usize, c0: usize, c1: usize| -> HNode {
        let mut u_part = Vec::with_capacity((r1 - r0) * k);
        for i in r0..r1 {
            u_part.extend_from_slice(&u[i * k..(i + 1) * k]);
        }
        let mut v_part = Vec::with_capacity(k * (c1 - c0));
        for p in 0..k {
            v_part.extend_from_slice(&v[p * n + c0..p * n + c1]);
        }
        HNode {
            t_min: node.t_min + r0,
            t_max: node.t_min + r1,
            s_min: node.s_min + c0,
            s_max: node.s_min + c1,
            kind: HNodeKind::Leaf { rank: k, singular_values: singular_values.clone(), u: u_part, v: v_part },
        }
    };
    [part(0, hm, 0, hn), part(0, hm, hn, n), part(hm, m, 0, hn), part(hm, m, hn, n)]
}

/// Builds a leaf from factors U (m x s) and V (s x n) with the lossy re-compression
/// (`rSVDofCompressed` from the lecture): QR of both factors, SVD of the small
/// core R_u R_v^T and truncation to at most `max_rank` singular values above `delta`.
/// The dense m x n product is never formed.
pub fn recompress(
    t_min: usize,
    t_max: usize,
    s_min: usize,
    s_max: usize,
    u: &Mat<f64>,
    v: &Mat<f64>,
    trunc: TruncParams,
) -> HNode {
    let (m, n, s) = (t_max - t_min, s_max - s_min, u.ncols());
    if s == 0 {
        return HNode::zero(t_min, t_max, s_min, s_max);
    }

    let vt = v.transpose().to_owned(); // n x s
    let qr_u = u.qr();
    let qr_v = vt.qr();
    let (q_u, r_u) = (qr_u.compute_thin_q(), qr_u.compute_thin_r());
    let (q_v, r_v) = (qr_v.compute_thin_q(), qr_v.compute_thin_r());

    let core = &r_u * r_v.transpose(); // min(m,s) x min(n,s)
    let svd = robust_thin_svd(&core);
    let (sigma, u_c, v_c) = (&svd.s, &svd.u, &svd.v);

    let mut k = 0;
    while k < sigma.len() && k < trunc.max_rank && sigma[k] >= trunc.delta {
        k += 1;
    }
    if k == 0 {
        return HNode::zero(t_min, t_max, s_min, s_max);
    }

    let u_new = &q_u * u_c.submatrix(0, 0, u_c.nrows(), k); // m x k
    let v_core = Mat::from_fn(k, v_c.nrows(), |p, j| sigma[p] * v_c.read(j, p)); // k x min(n,s)
    let v_new = &v_core * q_v.transpose(); // k x n

    let mut u_vec = Vec::with_capacity(m * k);
    for i in 0..m {
        for p in 0..k {
            u_vec.push(u_new.read(i, p));
        }
    }
    let mut v_vec = Vec::with_capacity(k * n);
    for p in 0..k {
        for j in 0..n {
            v_vec.push(v_new.read(p, j));
        }
    }
    HNode {
        t_min,
        t_max,
        s_min,
        s_max,
        kind: HNodeKind::Leaf {
            rank: k,
            singular_values: sigma[..k].to_vec(),
            u: u_vec,
            v: v_vec,
        },
    }
}

fn collapse(t_min: usize, t_max: usize, s_min: usize, s_max: usize, children: [HNode; 4]) -> HNode {
    if children.iter().all(|c| matches!(c.kind, HNodeKind::Zero)) {
        return HNode::zero(t_min, t_max, s_min, s_max);
    }
    HNode { t_min, t_max, s_min, s_max, kind: HNodeKind::Internal { children: Box::new(children) } }
}

/// C = A + B for two H-matrices built on the same quadtree partition.
pub fn hmatrix_add(a: &HNode, b: &HNode, trunc: TruncParams) -> HNode {
    match (&a.kind, &b.kind) {
        (HNodeKind::Zero, _) => b.clone(),
        (_, HNodeKind::Zero) => a.clone(),
        (HNodeKind::Leaf { rank: ka, u: ua, v: va, .. }, HNodeKind::Leaf { rank: kb, u: ub, v: vb, .. }) => {
            let (m, n) = (a.nrows(), a.ncols());
            let (ka, kb) = (*ka, *kb);
            let u_mat = mat_from_rows(ua, m, ka);
            let u_cat = Mat::from_fn(m, ka + kb, |i, p| {
                if p < ka { u_mat.read(i, p) } else { ub[i * kb + (p - ka)] }
            });
            let v_cat = Mat::from_fn(ka + kb, n, |p, j| {
                if p < ka { va[p * n + j] } else { vb[(p - ka) * n + j] }
            });
            recompress(a.t_min, a.t_max, a.s_min, a.s_max, &u_cat, &v_cat, trunc)
        }
        (HNodeKind::Internal { children: ca }, HNodeKind::Internal { children: cb }) => {
            let children = [
                hmatrix_add(&ca[0], &cb[0], trunc),
                hmatrix_add(&ca[1], &cb[1], trunc),
                hmatrix_add(&ca[2], &cb[2], trunc),
                hmatrix_add(&ca[3], &cb[3], trunc),
            ];
            collapse(a.t_min, a.t_max, a.s_min, a.s_max, children)
        }
        (HNodeKind::Leaf { .. }, HNodeKind::Internal { .. }) => {
            hmatrix_add(&split_into_internal(a), b, trunc)
        }
        (HNodeKind::Internal { .. }, HNodeKind::Leaf { .. }) => {
            hmatrix_add(a, &split_into_internal(b), trunc)
        }
    }
}

fn split_into_internal(leaf: &HNode) -> HNode {
    HNode {
        t_min: leaf.t_min,
        t_max: leaf.t_max,
        s_min: leaf.s_min,
        s_max: leaf.s_max,
        kind: HNodeKind::Internal { children: Box::new(split_leaf(leaf)) },
    }
}

/// C = A * B for two H-matrices built on the same quadtree partition.
pub fn hmatrix_mult(a: &HNode, b: &HNode, trunc: TruncParams) -> HNode {
    let (t_min, t_max, s_min, s_max) = (a.t_min, a.t_max, b.s_min, b.s_max);
    match (&a.kind, &b.kind) {
        (HNodeKind::Zero, _) | (_, HNodeKind::Zero) => HNode::zero(t_min, t_max, s_min, s_max),
        (HNodeKind::Leaf { rank: ka, u: ua, v: va, .. }, HNodeKind::Leaf { rank: kb, u: ub, v: vb, .. }) => {
            // U_a (V_a U_b) V_b: the small k_a x k_b matrix goes in the middle.
            let (m, p, n) = (a.nrows(), a.ncols(), b.ncols());
            let (ka, kb) = (*ka, *kb);
            let v_a = mat_from_rows(va, ka, p);
            let u_b = mat_from_rows(ub, p, kb);
            let middle = &v_a * &u_b; // ka x kb
            let (u_fac, v_fac) = if ka <= kb {
                let v_b = mat_from_rows(vb, kb, n);
                (mat_from_rows(ua, m, ka), &middle * &v_b)
            } else {
                let u_a = mat_from_rows(ua, m, ka);
                (&u_a * &middle, mat_from_rows(vb, kb, n))
            };
            recompress(t_min, t_max, s_min, s_max, &u_fac, &v_fac, trunc)
        }
        (HNodeKind::Internal { children: ca }, HNodeKind::Internal { children: cb }) => {
            let block = |i: usize, j: usize| {
                let first = hmatrix_mult(&ca[2 * i], &cb[j], trunc);
                let second = hmatrix_mult(&ca[2 * i + 1], &cb[2 + j], trunc);
                hmatrix_add(&first, &second, trunc)
            };
            collapse(t_min, t_max, s_min, s_max, [block(0, 0), block(0, 1), block(1, 0), block(1, 1)])
        }
        (HNodeKind::Leaf { .. }, HNodeKind::Internal { .. }) => {
            hmatrix_mult(&split_into_internal(a), b, trunc)
        }
        (HNodeKind::Internal { .. }, HNodeKind::Leaf { .. }) => {
            hmatrix_mult(a, &split_into_internal(b), trunc)
        }
    }
}
