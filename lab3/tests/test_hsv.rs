use hmatrix_svd::visual::{hsv_to_rgb_pixel, rgb_to_hsv_pixel};

fn assert_close(actual: (f64, f64, f64), expected: (f64, f64, f64)) {
    let diff = (actual.0 - expected.0)
        .abs()
        .max((actual.1 - expected.1).abs())
        .max((actual.2 - expected.2).abs());
    assert!(diff < 1e-9, "got {:?}, expected {:?}", actual, expected);
}

#[test]
fn test_rgb_to_hsv_known_colors() {
    assert_close(rgb_to_hsv_pixel(255.0, 0.0, 0.0), (0.0, 255.0, 255.0));
    assert_close(rgb_to_hsv_pixel(0.0, 255.0, 0.0), (85.0, 255.0, 255.0));
    assert_close(rgb_to_hsv_pixel(0.0, 0.0, 255.0), (170.0, 255.0, 255.0));
    assert_close(rgb_to_hsv_pixel(128.0, 128.0, 128.0), (0.0, 0.0, 128.0));
    assert_close(rgb_to_hsv_pixel(0.0, 0.0, 0.0), (0.0, 0.0, 0.0));
}

#[test]
fn test_hsv_roundtrip_is_lossless() {
    let levels = [0.0, 1.0, 17.0, 64.0, 127.0, 128.0, 200.0, 254.0, 255.0];
    for &r in &levels {
        for &g in &levels {
            for &b in &levels {
                let (h, s, v) = rgb_to_hsv_pixel(r, g, b);
                assert!((0.0..255.0).contains(&h));
                assert!((0.0..=255.0).contains(&s));
                assert!((0.0..=255.0).contains(&v));
                assert_close(hsv_to_rgb_pixel(h, s, v), (r, g, b));
            }
        }
    }
}

#[test]
fn test_hsv_to_rgb_wraps_hue_and_clamps_saturation_value() {
    assert_close(hsv_to_rgb_pixel(-5.0, 200.0, 100.0), hsv_to_rgb_pixel(250.0, 200.0, 100.0));
    assert_close(hsv_to_rgb_pixel(260.0, 200.0, 100.0), hsv_to_rgb_pixel(5.0, 200.0, 100.0));
    assert_close(hsv_to_rgb_pixel(255.0, 255.0, 255.0), (255.0, 0.0, 0.0));
    assert_close(hsv_to_rgb_pixel(-1e-17, 255.0, 255.0), (255.0, 0.0, 0.0));
    assert_close(hsv_to_rgb_pixel(85.0, 400.0, 300.0), (0.0, 255.0, 0.0));
    assert_close(hsv_to_rgb_pixel(85.0, -10.0, 90.0), (90.0, 90.0, 90.0));
}
