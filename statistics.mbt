// Internal numerical reductions shared by public statistics entry points.
// Neumaier compensation and corrected two-pass variance; no new public API.

///|
priv struct StableTotal {
  mut total : Double
  mut correction : Double
}

///|
fn StableTotal::new() -> StableTotal {
  { total: 0.0, correction: 0.0, }
}

///|
fn StableTotal::add(
  self : StableTotal,
  value : Double,
) -> Unit raise HealpixError {
  let next = self.total + value
  let error = if self.total.abs() >= value.abs() {
    self.total - next + value
  } else {
    value - next + self.total
  }
  let correction = self.correction + error
  if !finite(value) || !finite(next) || !finite(correction) {
    raise InvalidData
  }
  self.total = next
  self.correction = correction
}

///|
fn StableTotal::value(self : StableTotal) -> Double raise HealpixError {
  let value = self.total + self.correction
  if !finite(value) {
    raise InvalidData
  }
  // Canonicalize signed zero so equivalent multisets have identical output.
  if value == 0.0 {
    0.0
  } else {
    value
  }
}

///|
priv struct StableMoments {
  weight : Double
  sum : Double
  mean : Double
  variance : Double
}

///|
// Owns a fresh local array, never sorts caller-owned map/catalogue storage.
// Sort by both value and weight: sorting only by position or pixel retains the
// order dependence. Equal pairs have identical arithmetic contributions.
fn stable_moments(
  observations : Array[(Double, Double)],
) -> StableMoments raise HealpixError {
  if observations.is_empty() {
    raise InvalidData
  }
  observations.sort_by_key(pair => pair)
  let low = observations[0].0
  let high = observations[observations.length() - 1].0
  // A zero center preserves cancellation residues across signs. Otherwise
  // use the endpoint nearest zero to avoid losing a small within-sign spread.
  let anchor = if low <= 0.0 && high >= 0.0 {
    0.0
  } else if low > 0.0 {
    low
  } else {
    high
  }
  let mut max_weight = 0.0
  let weight = StableTotal::new()
  let sum = StableTotal::new()
  for (value, w) in observations {
    if !finite(value) || !finite(w) || w <= 0.0 {
      raise InvalidData
    }
    max_weight = max_weight.max(w)
    weight.add(w)
    sum.add(w * value)
  }
  let total_weight = weight.value()
  let scaled_weight = StableTotal::new()
  let shifted_sum = StableTotal::new()
  // Scaling weights before moments preserves equal subnormal weights and
  // avoids multiplying a small spread by a huge common weight factor.
  for (value, w) in observations {
    let scaled = w / max_weight
    if scaled == 0.0 {
      // Do not silently turn an included positive weight into a missing value.
      raise InvalidData
    }
    scaled_weight.add(scaled)
    shifted_sum.add((value - anchor) * scaled)
  }
  let normalizer = scaled_weight.value()
  let offset = shifted_sum.value() / normalizer
  let mean = anchor + offset
  if !finite(mean) {
    raise InvalidData
  }
  let squared = StableTotal::new()
  let residual = StableTotal::new()
  for (value, w) in observations {
    // Keep the center as anchor + offset in two parts. Subtracting the rounded
    // absolute mean would reintroduce the 1e16 + small-variation defect.
    let delta = value - anchor - offset
    let scaled = w / max_weight
    residual.add(scaled * delta)
    squared.add(scaled * delta * delta)
  }
  let uncorrected = squared.value() / normalizer
  let center_error = residual.value() / normalizer
  let correction = center_error * center_error
  let variance = uncorrected - correction
  if !finite(variance) || !finite(correction) {
    raise InvalidData
  }
  // Only a rounding-sized negative is clamped; never hide a broken moment.
  if variance < 0.0 && -variance > 32.0 * 2.220446049250313e-16 * uncorrected {
    raise InvalidData
  }
  { weight: total_weight, sum: sum.value(), mean, variance: variance.max(0.0), }
}
