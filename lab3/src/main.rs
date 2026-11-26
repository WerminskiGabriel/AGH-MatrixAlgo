use hmatrix_svd::experiments::hsv_runner::run_hsv_experiments;
use hmatrix_svd::experiments::runner::run_all_experiments;
use std::env;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().skip(1).collect();
    let hsv_mode = args.iter().any(|a| a == "--hsv");
    let img_path = args
        .iter()
        .find(|a| !a.starts_with("--"))
        .map(String::as_str)
        .unwrap_or("assets/input_512.png");

    println!("Hierarchical Matrix Compression CLI");
    println!("Input image path: {}", img_path);

    if hsv_mode {
        run_hsv_experiments(img_path)?;
    } else {
        run_all_experiments(img_path)?;
    }

    println!("All experiments and visualizations finished successfully.");
    Ok(())
}
