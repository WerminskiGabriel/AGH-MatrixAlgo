use faer::Mat;

/// All three HSV channels are stored in the [0, 255] range, like the RGB ones.
/// Hue is cyclic with period 255, so 0 and 255 denote the same color.
pub const HSV_RANGE: f64 = 255.0;

/// RGB in [0, 255] -> (H, S, V), each in [0, 255], without rounding.
pub fn rgb_to_hsv_pixel(r: f64, g: f64, b: f64) -> (f64, f64, f64) {
    let max = r.max(g).max(b);
    let chroma = max - r.min(g).min(b);

    let sector = if chroma == 0.0 {
        0.0
    } else if max == r {
        ((g - b) / chroma).rem_euclid(6.0)
    } else if max == g {
        (b - r) / chroma + 2.0
    } else {
        (r - g) / chroma + 4.0
    };
    let saturation = if max == 0.0 { 0.0 } else { chroma / max };

    (sector / 6.0 * HSV_RANGE, saturation * HSV_RANGE, max)
}

/// Inverse conversion. Accepts approximated (out of range) input:
/// hue is wrapped around the circle, saturation and value are clamped.
pub fn hsv_to_rgb_pixel(h: f64, s: f64, v: f64) -> (f64, f64, f64) {
    let sector = wrap_hue(h) / HSV_RANGE * 6.0;
    let saturation = s.clamp(0.0, HSV_RANGE) / HSV_RANGE;
    let value = v.clamp(0.0, HSV_RANGE);

    let chroma = value * saturation;
    let x = chroma * (1.0 - (sector.rem_euclid(2.0) - 1.0).abs());
    let m = value - chroma;

    let (r, g, b) = match sector as u32 {
        0 => (chroma, x, 0.0),
        1 => (x, chroma, 0.0),
        2 => (0.0, chroma, x),
        3 => (0.0, x, chroma),
        4 => (x, 0.0, chroma),
        _ => (chroma, 0.0, x),
    };
    (r + m, g + m, b + m)
}

#[inline]
pub fn wrap_hue(h: f64) -> f64 {
    h.rem_euclid(HSV_RANGE)
}

pub fn rgb_to_hsv(r: &Mat<f64>, g: &Mat<f64>, b: &Mat<f64>) -> (Mat<f64>, Mat<f64>, Mat<f64>) {
    convert_channels(r, g, b, rgb_to_hsv_pixel)
}

pub fn hsv_to_rgb(h: &Mat<f64>, s: &Mat<f64>, v: &Mat<f64>) -> (Mat<f64>, Mat<f64>, Mat<f64>) {
    convert_channels(h, s, v, hsv_to_rgb_pixel)
}

fn convert_channels(
    a: &Mat<f64>,
    b: &Mat<f64>,
    c: &Mat<f64>,
    convert: fn(f64, f64, f64) -> (f64, f64, f64),
) -> (Mat<f64>, Mat<f64>, Mat<f64>) {
    let (rows, cols) = (a.nrows(), a.ncols());
    let mut x = Mat::<f64>::zeros(rows, cols);
    let mut y = Mat::<f64>::zeros(rows, cols);
    let mut z = Mat::<f64>::zeros(rows, cols);
    for i in 0..rows {
        for j in 0..cols {
            let (p, q, t) = convert(a.read(i, j), b.read(i, j), c.read(i, j));
            x.write(i, j, p);
            y.write(i, j, q);
            z.write(i, j, t);
        }
    }
    (x, y, z)
}
