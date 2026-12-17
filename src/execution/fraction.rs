use std::cmp::Ordering;

#[derive(Clone, Copy)]
enum Threshold {
    Zero,
    One,
    Ratio(u128, u128),
    Approximate(f64),
}

impl Threshold {
    fn parse(literal: &str, allow_zero: bool) -> Option<Self> {
        let value = literal.parse::<f64>().ok()?;
        if !(0.0..=1.0).contains(&value) || (!allow_zero && value == 0.) {
            return None;
        }
        if let Some((num, den)) = decimal(literal) {
            return match num.cmp(&den) {
                Ordering::Greater => None,
                Ordering::Equal => Some(Self::One),
                Ordering::Less if num == 0 => allow_zero.then_some(Self::Zero),
                Ordering::Less => Some(Self::Ratio(num, den)),
            };
        }
        // A fraction too long for the rational representation can still
        // use the original floating point threshold.
        Some(if value == 0. {
            Self::Zero
        } else {
            Self::Approximate(value)
        })
    }

    fn is_zero(self) -> bool {
        matches!(self, Self::Zero)
    }

    fn accepts(self, shared: u64, span: u64) -> bool {
        if span == 0 {
            return false;
        }
        match self {
            Self::Zero => true,
            Self::One => shared >= span,
            Self::Ratio(num, den) => {
                let a = u128::from(shared);
                let b = u128::from(span);
                match (a.checked_mul(den), b.checked_mul(num)) {
                    (Some(left), Some(right)) => left >= right,
                    _ => compare_ratios(a, b, num, den).is_ge(),
                }
            }
            Self::Approximate(value) => shared as f64 / span as f64 >= value,
        }
    }
}

fn decimal(text: &str) -> Option<(u128, u128)> {
    let text = text.trim_start_matches(['+', '-']);
    let (base, exponent) = match text.split_once(['e', 'E']) {
        Some((base, exp)) => (base, exp.parse::<i32>().ok()?),
        None => (text, 0),
    };
    let (integer, fraction) = base.split_once('.').unwrap_or((base, ""));
    let digits = [integer, fraction].concat();
    let significant = digits.trim_end_matches('0');
    if significant.is_empty() {
        return Some((0, 1));
    }
    let scale = i32::try_from(fraction.len())
        .ok()?
        .checked_sub(exponent)?
        .checked_sub(i32::try_from(digits.len() - significant.len()).ok()?)?;
    let value: u128 = significant.parse().ok()?;
    if scale >= 0 {
        Some((value, 10_u128.checked_pow(scale.unsigned_abs())?))
    } else {
        Some((
            value.checked_mul(10_u128.checked_pow(scale.unsigned_abs())?)?,
            1,
        ))
    }
}

// Comparing the integer terms of the continued fractions avoids overflow.
fn compare_ratios(mut a: u128, mut b: u128, mut c: u128, mut d: u128) -> Ordering {
    let mut reversed = false;
    loop {
        let quotients = (a / b).cmp(&(c / d));
        let result = if !quotients.is_eq() {
            quotients
        } else {
            a %= b;
            c %= d;
            if a == 0 || c == 0 {
                a.cmp(&c)
            } else {
                (a, b, c, d) = (b, a, d, c);
                reversed = !reversed;
                continue;
            }
        };
        return if reversed { result.reverse() } else { result };
    }
}

/// An overlap fraction parsed from a decimal literal in the interval [0, 1].
#[derive(Clone, Copy)]
pub struct Fraction(Threshold);

impl Fraction {
    pub const ZERO: Self = Self(Threshold::Zero);

    /// Parse a decimal threshold, retaining an exact ratio where representable.
    pub fn parse(literal: &str, allow_zero: bool) -> Option<Self> {
        Threshold::parse(literal, allow_zero).map(Self)
    }

    pub fn is_zero(self) -> bool {
        self.0.is_zero()
    }

    pub fn accepts(self, shared: u64, span: u64) -> bool {
        self.0.accepts(shared, span)
    }
}

impl Default for Fraction {
    fn default() -> Self {
        Self::ZERO
    }
}
