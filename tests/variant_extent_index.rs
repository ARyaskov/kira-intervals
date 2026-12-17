#![cfg(feature = "alignment")]

use std::{
    path::Path,
    process::{Command, Output},
};

fn cli(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn ok(output: Output) -> Vec<u8> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

fn bcftools(dir: &Path, args: &[&str]) {
    ok(Command::new("bcftools")
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap());
}

#[test]
fn extent_directory_matches_full_scan_for_structural_variants_and_blocks() {
    if Command::new("bcftools").arg("--version").output().is_err() {
        assert!(std::env::var_os("KIRA_REQUIRE_HTS_TEST_TOOLS").is_none());
        return;
    }
    use std::fmt::Write as _;
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    let mut rows = String::from(concat!(
        "##fileformat=VCFv4.5\n",
        "##contig=<ID=c,length=5000>\n",
        "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length\">\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
        "##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Length\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n",
        "c\t100\tdel\tA\t<DEL>\t.\tPASS\tSVLEN=2300\t.\t.\n",
    ));
    for p in 101..=2400 {
        if p == 800 {
            rows.push_str("c\t800\tblock\tA\t<*>\t.\tPASS\t.\tLEN\t1600\n");
        }
        if p == 900 {
            rows.push_str("c\t900\tlegacy\tA\t<INV>\t.\tPASS\tEND=2400\t.\t.\n");
        }
        if p % 7 == 0 || p == 2300 {
            writeln!(rows, "c\t{p}\tsnp\tA\tG\t.\tPASS\t.\t.\t.").unwrap();
        }
        if p == 2300 {
            writeln!(rows, "c\t{p}\tsnp\tA\tG\t.\tPASS\t.\t.\t.").unwrap();
        }
    }
    std::fs::write(dir.join("source.vcf"), rows).unwrap();

    for (mode, file) in [("-Oz", "source.vcf.gz"), ("-Ob", "source.bcf")] {
        bcftools(dir, &["view", mode, "-o", file, "source.vcf"]);
        bcftools(dir, &["index", file]);
        let sidecar = format!("{file}.kve");
        ok(cli(
            dir,
            &["fetch", "-i", file, "--build-variant-index", &sidecar],
        ));
        assert!(
            !cli(dir, &["fetch", "-i", file, "--build-variant-index", file])
                .status
                .success()
        );

        let query = [
            "fetch",
            "-i",
            file,
            "--region",
            "c:2300-2300",
            "--coordinates",
            "hts",
            "--project",
            "--fetch-backend",
            "native",
        ];
        let expected = b"c\t99\t2400\nc\t799\t2399\nc\t899\t2400\nc\t2299\t2300\nc\t2299\t2300\n";
        assert_eq!(ok(cli(dir, &query)), expected);
        let accelerated = [&query[..], &["--variant-index", &sidecar]].concat();
        assert_eq!(ok(cli(dir, &accelerated)), expected);

        let index = std::fs::read_to_string(dir.join(&sidecar)).unwrap();
        assert!(index.lines().count() >= 4);
        std::fs::write(
            dir.join(&sidecar),
            index.replace("\t99\t2400", "\t99\t2200"),
        )
        .unwrap();
        assert_eq!(ok(cli(dir, &accelerated)), expected);

        std::fs::write(dir.join(&sidecar), index).unwrap();
        std::fs::rename(dir.join(file), dir.join("original")).unwrap();
        std::fs::copy(dir.join("original"), dir.join(file)).unwrap();
        assert_eq!(ok(cli(dir, &accelerated)), expected);
    }
}
