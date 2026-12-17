//! Formatting is independent of the physical coverage engine.
use super::*;

pub(super) fn write(
    out: Output<'_>,
    name: &str,
    result: CoverageResult,
    precise: bool,
) -> Result<(), Error> {
    use CoverageResult::*;
    match result {
        Count(n) => writeln!(out, "{name}\t{n}")?,
        Mean { area, length } => writeln!(
            out,
            "{name}\t{:.7}",
            coverage_ratio(area, length.into(), precise)
        )?,
        Breadth {
            count,
            covered,
            length,
        } => writeln!(
            out,
            "{name}\t{count}\t{covered}\t{length}\t{:.7}",
            coverage_ratio(covered.into(), length.into(), precise)
        )?,
        Bin {
            depth,
            bases,
            length,
        } => writeln!(
            out,
            "{name}\t{depth}\t{bases}\t{length}\t{:.7}",
            coverage_ratio(bases, length, precise)
        )?,
        Position { offset, depth } => writeln!(out, "{name}\t{offset}\t{depth}")?,
    }
    Ok(())
}

fn ratio(numerator: u128, denominator: u128) -> f64 {
    if denominator == 0 {
        0.0
    } else {
        numerator as f64 / denominator as f64
    }
}

// Only round to single precision at the BEDTools output boundary.
fn display_ratio(numerator: u128, denominator: u128) -> f32 {
    ratio(numerator, denominator) as f32
}

pub(super) struct CoverageRatio {
    numerator: u128,
    denominator: u128,
    high_precision: bool,
}

impl std::fmt::Display for CoverageRatio {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.high_precision {
            formatter.write_str(&crate::cli::numeric::decimal_ratio(
                self.numerator,
                self.denominator,
            ))
        } else {
            std::fmt::Display::fmt(&display_ratio(self.numerator, self.denominator), formatter)
        }
    }
}

pub(super) fn coverage_ratio(
    numerator: u128,
    denominator: u128,
    high_precision: bool,
) -> CoverageRatio {
    CoverageRatio {
        numerator,
        denominator,
        high_precision,
    }
}

#[test]
fn ratios_keep_precision_above_the_single_precision_integer_range() {
    assert!(ratio(16_777_217, 16_777_216) > 1.);
    assert_eq!(ratio(0, 0), 0.);
}

// The reference uses C++ defaultfloat with six significant digits here.
pub(super) fn report_ratio(numerator: u128, denominator: u128, high_precision: bool) -> String {
    if high_precision {
        return crate::cli::numeric::decimal_ratio(numerator, denominator);
    }
    let value = display_ratio(numerator, denominator);
    if value == 0.0 {
        return "0".to_owned();
    }
    let scientific = format!("{value:.5e}");
    let (mantissa, exponent) = scientific
        .split_once('e')
        .expect("scientific format contains an exponent");
    let exponent: i32 = exponent.parse().expect("scientific exponent is an integer");
    if (-4..6).contains(&exponent) {
        let precision = (5 - exponent) as usize;
        format!("{value:.precision$}")
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_owned()
    } else {
        format!(
            "{}e{exponent:+03}",
            mantissa.trim_end_matches('0').trim_end_matches('.')
        )
    }
}
