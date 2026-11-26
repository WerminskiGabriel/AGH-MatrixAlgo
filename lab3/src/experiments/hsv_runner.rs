use crate::experiments::models::{HsvCaseMetrics, HsvExperimentResults, SingularValueData};
use crate::experiments::runner::singular_value_data;
use crate::svd::calculate_rgb_metrics;
use crate::tree::{create_tree, decompress_hmatrix, HNode};
use crate::visual::{
    draw_hmatrix_structure, hsv_to_rgb, load_rgb_image, rgb_to_hsv, save_matrix_as_image,
    save_rgb_image, wrap_hue, HSV_RANGE,
};
use faer::Mat;
use std::fs;
use std::fs::File;
use std::io::Write;
use std::time::Instant;

const CHANNELS: [&str; 3] = ["h", "s", "v"];

type SigmaPicker = fn(&SingularValueData) -> f64;

/// delta = factor * sigma, where sigma is picked separately for every channel
/// and factors are given in (H, S, V) order.
/// case1..case6 mirror the RGB pipeline. opt1/opt2 were tuned for HSV
/// (highest compression found with RGB PSNR >= 32 dB): one common factor
/// in opt1, separate factors per channel in opt2.
const CONFIGS: [(&str, usize, [f64; 3], SigmaPicker); 8] = [
    ("case1", 1, [1.0; 3], |sv| sv.sigma_1),
    ("case2", 1, [1.0; 3], |sv| sv.sigma_512),
    ("case3", 1, [1.0; 3], |sv| sv.sigma_256),
    ("case4", 4, [1.0; 3], |sv| sv.sigma_1),
    ("case5", 4, [1.0; 3], |sv| sv.sigma_512),
    ("case6", 4, [1.0; 3], |sv| sv.sigma_256),
    ("opt1", 2, [0.75; 3], |sv| sv.sigma_256),
    ("opt2", 2, [0.5, 4.0, 2.0], |sv| sv.sigma_256),
];

/// HSV variant of the experiments. Writes only `hsv_*` files, RGB results stay untouched.
/// Quality is measured after converting the reconstruction back to RGB.
pub fn run_hsv_experiments(img_path: &str) -> Result<(), Box<dyn std::error::Error>> {
    println!("=== Start Hierarchical Matrix Compression (HSV channels) ===");
    fs::create_dir_all("results")?;
    fs::create_dir_all("typst/imgs")?;

    let (r_mat, g_mat, b_mat) = load_rgb_image(img_path)?;
    let n = r_mat.nrows();
    let (h_mat, s_mat, v_mat) = rgb_to_hsv(&r_mat, &g_mat, &b_mat);
    let originals = [&h_mat, &s_mat, &v_mat];

    for (mat, ch) in originals.iter().zip(CHANNELS) {
        save_matrix_as_image(mat, &format!("typst/imgs/hsv_orig_{}.png", ch))?;
    }

    let sv = [
        singular_value_data(&h_mat, "Hue", n),
        singular_value_data(&s_mat, "Saturation", n),
        singular_value_data(&v_mat, "Value", n),
    ];

    let mut cases = Vec::new();
    for (name, r, factors, pick_sigma) in CONFIGS {
        let deltas: Vec<f64> = sv
            .iter()
            .zip(factors)
            .map(|(data, factor)| factor * pick_sigma(data))
            .collect();

        let mut comp_flops = 0u64;
        let t_comp = Instant::now();
        let trees: Vec<HNode> = originals
            .iter()
            .zip(&deltas)
            .map(|(mat, &delta)| create_tree(mat, 0, n, 0, n, r, delta, &mut comp_flops))
            .collect();
        let compress_time_ms = t_comp.elapsed().as_secs_f64() * 1000.0;

        let mut rec: Vec<Mat<f64>> = (0..3).map(|_| Mat::zeros(n, n)).collect();
        let mut decomp_flops = 0u64;
        let t_decomp = Instant::now();
        for (tree, out) in trees.iter().zip(rec.iter_mut()) {
            decompress_hmatrix(tree, out, &mut decomp_flops);
        }
        let decompress_time_ms = t_decomp.elapsed().as_secs_f64() * 1000.0;

        for (tree, ch) in trees.iter().zip(CHANNELS) {
            draw_hmatrix_structure(tree, n, n, 512, &format!("typst/imgs/hsv_{}_tree_{}.png", name, ch))?;
        }

        // Channel previews show exactly the values used by the HSV -> RGB conversion.
        let hue_view = Mat::from_fn(n, n, |i, j| wrap_hue(rec[0].read(i, j)));
        let sat_view = Mat::from_fn(n, n, |i, j| rec[1].read(i, j).clamp(0.0, HSV_RANGE));
        let val_view = Mat::from_fn(n, n, |i, j| rec[2].read(i, j).clamp(0.0, HSV_RANGE));
        for (mat, ch) in [&hue_view, &sat_view, &val_view].iter().zip(CHANNELS) {
            save_matrix_as_image(mat, &format!("typst/imgs/hsv_{}_rec_{}.png", name, ch))?;
        }

        let (rec_r, rec_g, rec_b) = hsv_to_rgb(&rec[0], &rec[1], &rec[2]);
        save_rgb_image(&rec_r, &rec_g, &rec_b, &format!("typst/imgs/hsv_{}_rec_rgb.png", name))?;
        let (rel_frob_rgb, psnr_rgb) =
            calculate_rgb_metrics(&r_mat, &g_mat, &b_mat, &rec_r, &rec_g, &rec_b);

        let stored: Vec<usize> = trees.iter().map(|t| t.stored_floats()).collect();
        let stored_total: usize = stored.iter().sum();
        let dense_total = 3 * n * n;
        let counts: Vec<(usize, usize, usize)> = trees.iter().map(|t| t.node_counts()).collect();

        cases.push(HsvCaseMetrics {
            name: name.to_string(),
            r,
            delta_h: deltas[0], delta_s: deltas[1], delta_v: deltas[2],
            zero_leaves_h: counts[0].0, zero_leaves_s: counts[1].0, zero_leaves_v: counts[2].0,
            rank_leaves_h: counts[0].1, rank_leaves_s: counts[1].1, rank_leaves_v: counts[2].1,
            stored_floats_h: stored[0], stored_floats_s: stored[1], stored_floats_v: stored[2],
            compression_ratio: dense_total as f64 / stored_total.max(1) as f64,
            memory_savings_percent: (1.0 - stored_total as f64 / dense_total as f64) * 100.0,
            tree_memory_kb: trees.iter().map(|t| t.memory_bytes()).sum::<usize>() as f64 / 1024.0,
            rel_frob_rgb,
            psnr_rgb,
            compress_time_ms,
            decompress_time_ms,
        });
    }

    save_hsv_cases_csv("results/hsv_cases.csv", &cases)?;
    let [singular_values_h, singular_values_s, singular_values_v] = sv;
    let results = HsvExperimentResults {
        image_dim: n,
        singular_values_h,
        singular_values_s,
        singular_values_v,
        cases,
    };
    serde_json::to_writer_pretty(File::create("results/hsv_results.json")?, &results)?;

    println!("=== HSV computations and visualizations completed ===");
    Ok(())
}

fn save_hsv_cases_csv(path: &str, cases: &[HsvCaseMetrics]) -> Result<(), Box<dyn std::error::Error>> {
    let mut file = File::create(path)?;
    writeln!(
        file,
        "name,r,delta_h,delta_s,delta_v,compression_ratio,memory_savings_percent,tree_memory_kb,rel_frob_rgb,psnr_rgb,stored_floats_h,stored_floats_s,stored_floats_v"
    )?;
    for c in cases {
        writeln!(
            file,
            "{},{},{:.4},{:.4},{:.4},{:.4},{:.2},{:.2},{:.6},{:.2},{},{},{}",
            c.name, c.r, c.delta_h, c.delta_s, c.delta_v, c.compression_ratio,
            c.memory_savings_percent, c.tree_memory_kb, c.rel_frob_rgb, c.psnr_rgb,
            c.stored_floats_h, c.stored_floats_s, c.stored_floats_v
        )?;
    }
    Ok(())
}
