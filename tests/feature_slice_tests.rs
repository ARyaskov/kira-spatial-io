#![cfg(feature = "hdf5")]

use hdf5::{Group, types::FixedAscii};
use kira_spatial_io::{LoadConfig, load_feature_slice_gene, load_feature_slices};

#[test]
fn official_slices_align_mask_counts_and_umis_without_a_companion_file() {
    let path = std::env::temp_dir().join(format!("kira-io-slices-{}.h5", std::process::id()));
    let file = hdf5::File::create_excl(&path).unwrap();
    let features = file.create_group("features").unwrap();
    for (column, entries) in [
        ("name", ["same", "same"]),
        ("id", ["ENSMUSG00000068012", "ENSMUSG00000068034"]),
    ] {
        let entries = entries.map(|entry| FixedAscii::<18>::from_ascii(entry).unwrap());
        features
            .new_dataset_builder()
            .with_data(&entries)
            .create(column)
            .unwrap();
    }
    let triplets = |group: Group, rows: &[u32], cols: &[u32], data: &[u32]| {
        for (name, values) in [("row", rows), ("col", cols), ("data", data)] {
            group
                .new_dataset_builder()
                .with_data(values)
                .create(name)
                .unwrap();
        }
    };
    triplets(
        file.create_group("masks/filtered").unwrap(),
        &[2, 1],
        &[3, 4],
        &[1, 1],
    );
    triplets(
        file.create_group("feature_slices/0").unwrap(),
        &vec![2; 70_000],
        &vec![3; 70_000],
        &vec![1; 70_000],
    );
    triplets(
        file.create_group("umis/total").unwrap(),
        &[2, 1],
        &[3, 4],
        &[11, 10],
    );
    drop(file);

    let config = LoadConfig {
        memory_budget_mb: 1,
        ..LoadConfig::default()
    };
    let loaded = load_feature_slices(
        &path,
        &["ENSMUSG00000068012".into(), "ENSMUSG00000068034".into()],
        true,
        config.clone(),
    )
    .unwrap();
    assert_eq!(loaded.domain.grid_row.as_deref(), Some(&[1, 2][..]));
    assert_eq!(loaded.domain.grid_col.as_deref(), Some(&[4, 3][..]));
    assert_eq!(loaded.values, [vec![0.0, 70_000.0], vec![0.0, 0.0]]);
    assert_eq!(loaded.library_sizes, Some(vec![10.0, 11.0]));
    assert!(
        load_feature_slice_gene(&path, "same", config)
            .unwrap_err()
            .to_string()
            .contains("ambiguous")
    );
    let zero_budget = LoadConfig {
        memory_budget_mb: 0,
        ..LoadConfig::default()
    };
    let error = load_feature_slice_gene(&path, "ENSMUSG00000068012", zero_budget).unwrap_err();
    assert!(matches!(
        error,
        kira_spatial_io::SpatialIoError::MemoryLimitExceeded(_)
    ));
    std::fs::remove_file(path).unwrap();
}
