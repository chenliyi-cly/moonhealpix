// Exact dyadic reductions shared by map and catalogue statistics.

///|
priv struct StableMoments {
  weight : Double
  sum : Double
  mean : Double
  variance : Double
}

///|
// A finite binary64 is an integer significand times 2^unit_exponent.
// Zero and subnormal numbers have no implicit high bit.
fn unit_exponent(x : Double) -> Int32 {
  (x.abs().reinterpret_as_int64() >> 52).to_int().max(1) - 1075
}

///|
fn aligned_integer(x : Double, base : Int32) -> @bigint.BigInt {
  if x == 0.0 {
    return 0N
  }
  let bits = x.abs().reinterpret_as_int64()
  let biased = (bits >> 52).to_int()
  let mantissa = (bits & 0x000fffffffffffffL) |
    (if biased == 0 { 0L } else { 1L << 52 })
  let v = @bigint.BigInt::from_int64(mantissa) << (biased.max(1) - 1075 - base)
  if x < 0.0 {
    -v
  } else {
    v
  }
}

///|
// Round n/d * 2^scale once, ties to even. d is strictly positive. Keep
// the remainder exact even when the result lies on the subnormal boundary.
fn rounded_ratio(
  n : @bigint.BigInt,
  d : @bigint.BigInt,
  scale : Int32,
) -> Double raise HealpixError {
  if n.is_zero() {
    return 0.0
  }
  let a = n.abs()
  let k = a.bit_length() - d.bit_length()
  let below = if k >= 0 { a < d << k } else { a << -k < d }
  let power = (scale + k - (if below { 1 } else { 0 })).max(-1022)
  if power > 1023 {
    raise InvalidData
  }
  let shift = scale - power + 52
  let num = if shift > 0 { a << shift } else { a }
  let den = if shift < 0 { d << -shift } else { d }
  let quotient = num / den
  let twice = (num - quotient * den) << 1
  let m = quotient.to_int64()
  let up = twice > den || (twice == den && (m & 1L) != 0L)
  // The leading bit contributes the last exponent unit for normals. A
  // rounding carry can move either a subnormal or a normal up one binade.
  let bits = ((power + 1022).to_int64() << 52) + m + (if up { 1L } else { 0L })
  let result = bits.reinterpret_as_double()
  if !finite(result) {
    raise InvalidData
  }
  if n < 0N && result != 0.0 {
    -result
  } else {
    result
  }
}

///|
// Accumulate W, S = sum(w*x), Q = sum(w*x*x) in two common binary
// units. Exact integer subtraction in Q*W - S*S cannot lose a small
// spread or a cancellation residue. Width is bounded by binary64 exponents
// and the Int32 sample count, not by the magnitude of the physical units.
fn stable_moments(
  observations : Array[(Double, Double)],
) -> StableMoments raise HealpixError {
  if observations.is_empty() {
    raise InvalidData
  }
  let mut vx = 971
  let mut wx = 971
  let mut min_weight = @double.infinity
  let mut max_weight = 0.0
  for (v, w) in observations {
    if !finite(v) || !finite(w) || w <= 0.0 || !finite(v * w) {
      raise InvalidData
    }
    if v != 0.0 {
      vx = vx.min(unit_exponent(v))
    }
    wx = wx.min(unit_exponent(w))
    min_weight = min_weight.min(w)
    max_weight = max_weight.max(w)
  }
  if min_weight / max_weight == 0.0 {
    raise InvalidData
  }
  if observations.length() == 1 {
    let (v, w) = observations[0]
    return { weight: w, sum: v * w + 0.0, mean: v + 0.0, variance: 0.0, }
  }
  let mut weight = 0N
  let mut sum = 0N
  let mut squared = 0N
  for (v, w) in observations {
    let wi = aligned_integer(w, wx)
    let xi = aligned_integer(v, vx)
    let product = wi * xi
    weight = weight + wi
    sum = sum + product
    squared = squared + product * xi
  }
  {
    weight: rounded_ratio(weight, 1N, wx),
    sum: rounded_ratio(sum, 1N, vx + wx),
    mean: rounded_ratio(sum, weight, vx),
    variance: rounded_ratio(
      squared * weight - sum * sum,
      weight * weight,
      2 * vx,
    ),
  }
}
