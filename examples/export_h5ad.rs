use std::path::PathBuf;

use kira_spatial_io::{Dataset, LoadConfig, write_h5ad};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).map(PathBuf::from).collect();
    let [input, output] = args.as_slice() else {
        return Err(
            "usage: export_h5ad <10x-directory|matrix.h5|dataset.bin> <output.h5ad>".into(),
        );
    };
    let dataset = if input.is_dir() {
        Dataset::open_10x(input, LoadConfig::default())?
    } else if input
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("h5"))
    {
        Dataset::open_h5(input, LoadConfig::default())?
    } else {
        Dataset::from_kira_bin(input)?
    };
    write_h5ad(output, &dataset)?;
    Ok(())
}
