use kira_intervals::execution::Fraction;

#[derive(Clone, Copy)]
pub(super) enum Threshold {
    Zero,
    Configured(Fraction),
}

impl Threshold {
    pub(super) fn parse(literal: &str, allow_zero: bool) -> Option<Self> {
        Fraction::parse(literal, allow_zero).map(Self::Configured)
    }

    pub(super) fn is_zero(self) -> bool {
        self.fraction().is_zero()
    }

    pub(super) fn accepts(self, overlap: u64, length: u64) -> bool {
        self.fraction().accepts(overlap, length)
    }

    fn fraction(self) -> Fraction {
        match self {
            Self::Zero => Fraction::ZERO,
            Self::Configured(value) => value,
        }
    }
}

/// Print up to 20 significant decimal digits directly from the integer ratio.
/// The fractional expansion is truncated after that precision.
pub(super) fn decimal_ratio(numerator: u128, denominator: u128) -> String {
    if numerator == 0 || denominator == 0 {
        return "0".into();
    }
    let integer = numerator / denominator;
    let mut result = integer.to_string();
    let mut remaining = numerator % denominator;
    if remaining == 0 || result.len() >= 20 {
        return result;
    }
    let mut digits = if integer == 0 { 0 } else { result.len() };
    result.push('.');
    while digits < 20 && remaining != 0 {
        let (digit, rest) = next_digit(remaining, denominator);
        result.push(char::from(b'0' + digit));
        if digits != 0 || digit != 0 {
            digits += 1;
        }
        remaining = rest;
    }
    result
}

fn next_digit(remainder: u128, denominator: u128) -> (u8, u128) {
    if let Some(x) = remainder.checked_mul(10) {
        return ((x / denominator) as u8, x % denominator);
    }
    let mut digit = 0;
    let mut result = 0;
    for _ in 0..10 {
        if result >= denominator - remainder {
            result -= denominator - remainder;
            digit += 1;
        } else {
            result += remainder;
        }
    }
    (digit, result)
}
