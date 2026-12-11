use faer::Mat;

pub fn frobenius_error(orig: &Mat<f64>, rec: &Mat<f64>) -> (f64, f64, f64) {
    let (rows, cols) = (orig.nrows(), orig.ncols());
    let mut diff_sum_sq = 0.0;
    let mut orig_sum_sq = 0.0;

    for i in 0..rows {
        for j in 0..cols {
            let o = orig.read(i, j);
            let r = rec.read(i, j);
            let d = o - r;
            diff_sum_sq += d * d;
            orig_sum_sq += o * o;
        }
    }

    let diff_frob = diff_sum_sq.sqrt();
    let orig_frob = orig_sum_sq.sqrt();
    let rel_frob = if orig_frob > 0.0 {
        diff_frob / orig_frob
    } else {
        0.0
    };
    (diff_frob, orig_frob, rel_frob)
}
