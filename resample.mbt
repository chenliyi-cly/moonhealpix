///|
/// Mean: intensive field. Sum: integrated quantity per pixel.
#derive(Eq, Debug)
pub(all) enum ResampleMode {
  Mean
  Sum
}

///|
pub extend ResampleMode with Eq::{equal, not_equal}

///|
pub extend ResampleMode with @debug.Debug::{to_repr}

///|
/// Exact hierarchy-based resolution changes, preserving the input ordering.
/// Downsampling ignores missing children; no valid children yields None.
/// Upsampling repeats a Mean value or divides a Sum among descendants.
/// This is not harmonic resampling or interpolation at arbitrary directions.
pub fn ScalarMap::resample(
  self : ScalarMap,
  target : Grid,
  mode : ResampleMode,
  max_pixels : Int32,
) -> ScalarMap raise HealpixError {
  if max_pixels < 0 || target.npix > max_pixels {
    raise ResourceLimit
  }
  if target == self.grid {
    return { grid: target, ordering: self.ordering, data: self.data.copy(), }
  }
  let data : Array[Double?] = Array::make(target.npix, None)
  if target.level < self.grid.level {
    let bits = 2 * (self.grid.level - target.level)
    // NESTED children form one contiguous interval per parent. Only one
    // exact accumulator is live, even for a large target. Align it to each
    // smaller binary unit before adding, and round after division for Mean.
    for parent = 0; parent < target.npix; parent = parent + 1 {
      let mut base = 971
      let mut total = 0N
      let mut count = 0
      let end = (parent + 1) << bits
      for child = parent << bits; child < end; child = child + 1 {
        let p = self.grid.convert(child, Nested, self.ordering)
        if self.data[p] is Some(value) {
          count += 1
          if value != 0.0 {
            let e = unit_exponent(value)
            if e < base {
              if !total.is_zero() {
                total = total << (base - e)
              }
              base = e
            }
            total = total + aligned_integer(value, base)
          }
        }
      }
      if count > 0 {
        let divisor = match mode {
          Sum => 1N
          Mean => @bigint.BigInt::from_int(count)
        }
        data[parent] = Some(rounded_ratio(total, divisor, base))
      }
    }
  } else {
    let bits = 2 * (target.level - self.grid.level)
    let divisor = (1 << bits).to_double()
    for p = 0; p < target.npix; p = p + 1 {
      let parent = self.grid.convert(p >> bits, Nested, self.ordering)
      data[p] = match self.data[parent] {
        None => None
        Some(v) =>
          Some(
            match mode {
              Mean => v
              Sum => v / divisor
            },
          )
      }
    }
  }
  let nested_map : ScalarMap = { grid: target, ordering: Nested, data, }
  nested_map.reorder(self.ordering)
}
