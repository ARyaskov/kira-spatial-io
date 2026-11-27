#![cfg(feature = "parquet")]

use std::fs;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use arrow2::array::{Array, BooleanArray, Float32Array, UInt32Array, UInt64Array, Utf8Array};
use arrow2::chunk::Chunk;
use arrow2::datatypes::{DataType, Field, Schema};
use arrow2::io::parquet::write::{
    CompressionOptions, Encoding, FileWriter, RowGroupIterator, Version, WriteOptions, transverse,
};
use kira_spatial_io::{Dataset, LoadConfig};

#[test]
fn open_10x_hd_attaches_sorted_parquet_mapping_when_present() {
    let root = temp_dir_path("parquet_mapping_hd");
    write_bin_dataset(&root, 8).expect("write bin fixture");
    write_mapping_parquet(&root.join("barcode_mappings.parquet")).expect("write parquet");

    let ds = Dataset::open_10x(&root, LoadConfig::default()).expect("open_10x");
    let mapping = ds.barcode_mapping().expect("mapping present");

    assert_eq!(mapping.rows.len(), 3);
    assert_eq!(mapping.rows[0].barcode, "BC1");
    assert_eq!(mapping.rows[0].grid_row, Some(1));
    assert_eq!(mapping.rows[1].barcode, "BC1");
    assert_eq!(mapping.rows[1].grid_row, Some(2));
    assert_eq!(mapping.rows[2].barcode, "BC2");

    assert_eq!(ds.metadata_json()["tenx"]["barcode_mapping_present"], true);
    assert_eq!(ds.metadata_json()["tenx"]["barcode_mapping_rows"], 3);
    assert_eq!(ds.metadata_json()["tenx"]["mapping_has_duplicates"], true);

    fs::remove_dir_all(&root).expect("cleanup");
}

#[test]
fn parquet_mapping_respects_low_memory_budget() {
    let root = temp_dir_path("parquet_mapping_budget");
    write_bin_dataset(&root, 8).expect("write bin fixture");
    write_mapping_parquet(&root.join("barcode_mappings.parquet")).expect("write parquet");

    let err = Dataset::open_10x(
        &root,
        LoadConfig {
            memory_budget_mb: 0,
            ..LoadConfig::default()
        },
    )
    .expect_err("should fail with tiny budget");

    assert!(
        err.to_string().contains("memory limit exceeded"),
        "actual error: {err}"
    );

    fs::remove_dir_all(&root).expect("cleanup");
}

#[test]
fn open_hd_square_folder_with_official_tissue_positions() {
    let root = temp_dir_path("square_positions");
    write_bin_dataset(&root, 8).unwrap();
    let bins = root.join("binned_outputs");
    let square = bins.join("square_008um");
    fs::rename(bins.join("bin_8um"), &square).unwrap();
    fs::remove_file(square.join("spatial/tissue_positions.csv")).unwrap();

    let schema = Schema::from(vec![
        Field::new("barcode", DataType::Utf8, false),
        Field::new("in_tissue", DataType::Boolean, false),
        Field::new("array_row", DataType::UInt32, false),
        Field::new("array_col", DataType::UInt32, false),
        Field::new("pxl_row_in_fullres", DataType::Float32, false),
        Field::new("pxl_col_in_fullres", DataType::Float32, false),
    ]);
    let chunk: Chunk<Box<dyn Array>> = Chunk::new(vec![
        Box::new(Utf8Array::<i32>::from_slice(["BC2", "OUTSIDE", "BC1"])),
        Box::new(BooleanArray::from_slice([true, false, false])),
        Box::new(UInt32Array::from_slice([7, 9, 4])),
        Box::new(UInt32Array::from_slice([8, 9, 5])),
        Box::new(Float32Array::from_slice([123.5, 100.0, 132.75])),
        Box::new(Float32Array::from_slice([55.5, 100.0, 67.25])),
    ]);
    write_parquet(
        &square.join("spatial/tissue_positions.parquet"),
        schema,
        chunk,
    )
    .unwrap();

    let ds = Dataset::open_10x(&root, LoadConfig::default()).unwrap();
    let domain = ds.spatial_domain();
    assert_eq!(domain.grid_row.as_deref(), Some([4, 7].as_slice()));
    assert_eq!(domain.grid_col.as_deref(), Some([5, 8].as_slice()));
    assert_eq!(domain.x, [67.25, 55.5]);
    assert_eq!(domain.y, [132.75, 123.5]);
    assert!(!domain.tissue_mask[0]);
    assert!(domain.tissue_mask[1]);
    assert_eq!(ds.metadata_core().bin_level, 2);
    assert_eq!(ds.expression_csr().data, [5.0, 1.0, 6.0]);
    fs::remove_dir_all(&root).unwrap();
}

#[test]
fn segmented_mapping_preserves_parent_barcodes_and_cell_membership() {
    let root = temp_dir_path("segmented_mapping");
    write_bin_dataset(&root, 8).unwrap();
    let schema = Schema::from(vec![
        Field::new("Square_002um", DataType::Utf8, false),
        Field::new("Square_008um", DataType::Utf8, false),
        Field::new("Square_016um", DataType::Utf8, false),
        Field::new("Cell_id", DataType::Utf8, false),
        Field::new("In_nucleus", DataType::Boolean, false),
        Field::new("In_cell", DataType::Boolean, false),
    ]);
    let chunk: Chunk<Box<dyn Array>> = Chunk::new(vec![
        Box::new(Utf8Array::<i32>::from_slice(["s_002um_00001_00002"])),
        Box::new(Utf8Array::<i32>::from_slice(["s_008um_00000_00000"])),
        Box::new(Utf8Array::<i32>::from_slice(["s_016um_00000_00000"])),
        Box::new(Utf8Array::<i32>::from_slice(["cellid_000199028"])),
        Box::new(BooleanArray::from_slice([false])),
        Box::new(BooleanArray::from_slice([true])),
    ]);
    write_parquet(&root.join("barcode_mappings.parquet"), schema, chunk).unwrap();
    let dataset = Dataset::open_10x(&root, LoadConfig::default()).unwrap();
    let row = &dataset.barcode_mapping().unwrap().rows[0];
    assert_eq!(row.barcode, "s_002um_00001_00002");
    assert_eq!(row.square_008um.as_deref(), Some("s_008um_00000_00000"));
    assert_eq!(row.square_016um.as_deref(), Some("s_016um_00000_00000"));
    assert_eq!(row.cell_id, Some(199028));
    assert_eq!(row.cell_label.as_deref(), Some("cellid_000199028"));
    assert_eq!((row.in_nucleus, row.in_cell), (Some(false), Some(true)));
    fs::remove_dir_all(&root).unwrap();
}

fn write_mapping_parquet(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let schema = Schema::from(vec![
        Field::new("barcode", DataType::Utf8, false),
        Field::new("cell_id", DataType::UInt64, true),
        Field::new("row", DataType::UInt32, true),
        Field::new("col", DataType::UInt32, true),
        Field::new("x", DataType::Float32, true),
        Field::new("y", DataType::Float32, true),
    ]);

    let chunk = Chunk::new(vec![
        Box::new(Utf8Array::<i32>::from_slice(["BC2", "BC1", "BC1"])) as Box<dyn Array>,
        Box::new(UInt64Array::from([Some(200), Some(101), Some(100)])) as Box<dyn Array>,
        Box::new(UInt32Array::from([Some(9), Some(2), Some(1)])) as Box<dyn Array>,
        Box::new(UInt32Array::from([Some(3), Some(2), Some(1)])) as Box<dyn Array>,
        Box::new(Float32Array::from([Some(50.0), Some(20.0), Some(10.0)])) as Box<dyn Array>,
        Box::new(Float32Array::from([Some(51.0), Some(21.0), Some(11.0)])) as Box<dyn Array>,
    ]);

    write_parquet(path, schema, chunk)
}

fn write_parquet(
    path: &Path,
    schema: Schema,
    chunk: Chunk<Box<dyn Array>>,
) -> Result<(), Box<dyn std::error::Error>> {
    let options = WriteOptions {
        write_statistics: false,
        version: Version::V2,
        compression: CompressionOptions::Uncompressed,
        data_pagesize_limit: None,
    };

    let encodings = schema
        .fields
        .iter()
        .map(|f| transverse(&f.data_type, |_| Encoding::Plain))
        .collect::<Vec<_>>();

    let row_groups =
        RowGroupIterator::try_new(std::iter::once(Ok(chunk)), &schema, options, encodings)?;

    let file = std::fs::File::create(path)?;
    let mut writer = FileWriter::try_new(file, schema, options)?;
    for row_group in row_groups {
        writer.write(row_group?)?;
    }
    writer.end(None)?;
    Ok(())
}

fn write_bin_dataset(root: &Path, um: u32) -> std::io::Result<()> {
    let bin_dir = root.join("binned_outputs").join(format!("bin_{}um", um));
    let matrix_dir = bin_dir.join("filtered_feature_bc_matrix");
    let spatial_dir = bin_dir.join("spatial");

    fs::create_dir_all(&matrix_dir)?;
    fs::create_dir_all(&spatial_dir)?;

    fs::write(matrix_dir.join("barcodes.tsv"), "BC1\nBC2\n")?;
    fs::write(
        matrix_dir.join("features.tsv"),
        "gene_b\tGeneB\tGene Expression\ngene_a\tGeneA\tGene Expression\n",
    )?;

    let mtx = "%%MatrixMarket matrix coordinate integer general\n2 2 3\n2 1 5\n1 2 6\n2 2 1\n";
    fs::write(matrix_dir.join("matrix.mtx"), mtx)?;

    fs::write(
        spatial_dir.join("tissue_positions.csv"),
        "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\nBC2,1,1,2,10,20\nBC1,0,1,1,11,19\n",
    )?;

    Ok(())
}

fn temp_dir_path(tag: &str) -> PathBuf {
    let ts = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("time")
        .as_nanos();
    std::env::temp_dir().join(format!("kira_spatial_io_{tag}_{ts}"))
}
