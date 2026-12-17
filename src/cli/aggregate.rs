use super::*;

pub(super) enum Aggregate {
    Count(u64),
    Total {
        sum: f64,
        correction: f64,
        count: u64,
        mean: bool,
    },
    Extreme {
        value: f64,
        min: bool,
    },
    Median(Vec<f64>),
    Distinct(BTreeSet<String>),
    Collapse(Option<String>),
}

impl Aggregate {
    pub fn new(op: &str) -> Result<Self, Error> {
        Ok(match op {
            "sum" | "mean" => Self::Total {
                sum: 0.,
                correction: 0.,
                count: 0,
                mean: op == "mean",
            },
            "min" | "max" => Self::Extreme {
                value: if op == "min" {
                    f64::INFINITY
                } else {
                    f64::NEG_INFINITY
                },
                min: op == "min",
            },
            "count" => Self::Count(0),
            "median" => Self::Median(Vec::new()),
            "distinct" => Self::Distinct(BTreeSet::new()),
            "collapse" => Self::Collapse(None),
            _ => return Err(invalid(format!("unsupported aggregation {op:?}"))),
        })
    }

    pub fn push(&mut self, field: &str, remaining: &mut usize) -> Result<(), Error> {
        let mut reserve = |bytes| -> Result<(), Error> {
            *remaining = remaining
                .checked_sub(bytes)
                .ok_or_else(|| invalid("aggregation exceeds --memory-limit"))?;
            Ok(())
        };
        let number = || {
            field
                .parse::<f64>()
                .ok()
                .filter(|n| n.is_finite())
                .ok_or_else(|| invalid(format!("invalid finite numeric value {field:?}")))
        };
        match self {
            Self::Count(n) => *n += 1,
            Self::Total {
                sum,
                correction,
                count,
                ..
            } => {
                // Neumaier compensation also handles an incoming term larger than the sum.
                let x = number()?;
                let next = *sum + x;
                *correction += if sum.abs() >= x.abs() {
                    (*sum - next) + x
                } else {
                    (x - next) + *sum
                };
                *sum = next;
                *count += 1;
            }
            Self::Extreme { value, min } => {
                *value = if *min {
                    value.min(number()?)
                } else {
                    value.max(number()?)
                }
            }
            Self::Median(values) => {
                reserve(2 * size_of::<f64>())?;
                values.push(number()?);
            }
            Self::Distinct(values) => {
                if !values.contains(field) {
                    reserve(96 + field.len() * 2)?;
                    values.insert(field.to_owned());
                }
            }
            Self::Collapse(values) => {
                reserve((field.len() + 1) * 2)?;
                if let Some(text) = values {
                    text.push(',');
                    text.push_str(field);
                } else {
                    *values = Some(field.to_owned());
                }
            }
        }
        Ok(())
    }

    // Called only for nonempty groups.
    pub fn finish(self) -> Result<String, Error> {
        let result = match self {
            Self::Count(n) => return Ok(n.to_string()),
            Self::Total {
                sum,
                correction,
                count,
                mean,
            } => (sum + correction) / if mean { count as f64 } else { 1. },
            Self::Extreme { value, .. } => value,
            Self::Median(mut values) => {
                let n = values.len();
                let (lower, middle, _) = values.select_nth_unstable_by(n / 2, f64::total_cmp);
                if n.is_multiple_of(2) {
                    middle.midpoint(*lower.iter().max_by(|a, b| a.total_cmp(b)).unwrap())
                } else {
                    *middle
                }
            }
            Self::Distinct(values) => return Ok(values.into_iter().collect::<Vec<_>>().join(",")),
            Self::Collapse(text) => return Ok(text.unwrap_or_default()),
        };
        if !result.is_finite() {
            return Err(invalid("numeric aggregation overflow"));
        }
        Ok(result.to_string())
    }
}
