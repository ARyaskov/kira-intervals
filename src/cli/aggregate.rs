use super::*;

pub(super) enum Aggregate {
    Count(u64),
    Total {
        sum: f64,
        correction: f64,
        scale: f64,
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
                scale: 1.,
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
        self.push_cached(field, None, remaining)
    }

    pub fn push_cached(
        &mut self,
        field: &str,
        cached: Option<f64>,
        remaining: &mut usize,
    ) -> Result<(), Error> {
        let mut reserve = |bytes| -> Result<(), Error> {
            *remaining = remaining
                .checked_sub(bytes)
                .ok_or_else(|| invalid("aggregation exceeds --memory-limit"))?;
            Ok(())
        };
        let number = || {
            cached
                .or_else(|| field.parse::<f64>().ok())
                .filter(|n| n.is_finite())
                .ok_or_else(|| invalid(format!("invalid finite numeric value {field:?}")))
        };
        match self {
            Self::Count(n) => *n += 1,
            Self::Total {
                sum,
                correction,
                scale,
                count,
                ..
            } => {
                let mut x = number()? * *scale;
                loop {
                    let next = *sum + x;
                    if next.is_finite() {
                        // Neumaier compensation handles terms larger than the sum.
                        let error = if sum.abs() >= x.abs() {
                            (*sum - next) + x
                        } else {
                            (x - next) + *sum
                        };
                        let corrected = *correction + error;
                        if corrected.is_finite() {
                            *sum = next;
                            *correction = corrected;
                            break;
                        }
                    }
                    // Powers of two retain the significands of normal values.
                    // Only reduce the scale when necessary to avoid overflow.
                    *scale *= 0.5;
                    *sum *= 0.5;
                    *correction *= 0.5;
                    x *= 0.5;
                }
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
                    reserve(96 + field.len())?;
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
    pub fn write(self, out: Output<'_>) -> Result<(), Error> {
        if let Self::Distinct(values) = self {
            for (i, value) in values.into_iter().enumerate() {
                if i != 0 {
                    out.write_all(b",")?;
                }
                out.write_all(value.as_bytes())?;
            }
        } else {
            out.write_all(self.finish()?.as_bytes())?;
        }
        Ok(())
    }

    fn finish(self) -> Result<String, Error> {
        let result = match self {
            Self::Count(n) => return Ok(n.to_string()),
            Self::Total {
                sum,
                correction,
                scale,
                count,
                mean,
            } => {
                let divisor = if mean { count as f64 } else { 1. };
                let total = sum + correction;
                let normalized = if total.is_finite() {
                    total / divisor
                } else {
                    sum / divisor + correction / divisor
                };
                normalized / scale
            }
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
            Self::Distinct(_) => unreachable!("distinct values stream directly to the writer"),
            Self::Collapse(text) => return Ok(text.unwrap_or_default()),
        };
        if !result.is_finite() {
            return Err(invalid("numeric aggregation overflow"));
        }
        Ok(result.to_string())
    }
}
