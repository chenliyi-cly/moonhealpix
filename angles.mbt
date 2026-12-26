///|
/// Radians; longitude is canonicalized to [0, 2*pi), latitude to [-pi/2, pi/2].
pub struct LonLat {
  lon : Double
  lat : Double
  // Preserve the input unit for differences. Converting both endpoints
  // before subtracting can tilt a nearly antipodal edge by many pixels.
  // Retain the signed radian remainder as well: adding a full turn to
  // a tiny western offset discards the very bits required at the seam.
  priv phase_lon : Double
  priv lon_deg : Double?
  priv lat_deg : Double?
  priv ring_count : Int32
}

///|
// A canonical binary64 projection alone is not an identity: a negative
// input just west of an edge can round onto the edge when wrapped. Use a
// key per point (not a pairwise epsilon) to keep equality transitive.
// On the decimal grid also recognize an exact public radian projection.
fn coord_key(x : Double, source : Double?, lon : Bool) -> (Bool, Double) {
  match decimal_angle(x, source) {
    // A negative radian was not read from the canonical accessor. A
    // signed degree projection alone can actually be the neighbour west
    // of a grid meridian; require both the signed quarter-turn and
    // the normalized projection to give exactly the same phase.
    Some(d) if lon &&
      source is None &&
      x < 0.0 &&
      (
        x != d / 90.0 * (@math.PI / 2.0) ||
        !equal_phase(x, deg_to_rad(degree_on_branch(d, false)), @math.PI)
      ) => (false, x)
    Some(d) if lon => (true, box_degree_phase(d))
    Some(d) => (true, d)
    None => (false, x)
  }
}

///|
pub impl Eq for LonLat with fn equal(a, b) {
  a.lon == b.lon &&
  a.lat == b.lat &&
  coord_key(a.phase_lon, a.lon_deg, true) ==
  coord_key(b.phase_lon, b.lon_deg, true) &&
  coord_key(a.lat, a.lat_deg, false) == coord_key(b.lat, b.lat_deg, false)
}

///|
#derive(Debug)
priv struct AngleView {
  lon : Double
  lat : Double
}

///|
pub impl @debug.Debug for LonLat with fn to_repr(self) {
  let view : AngleView = { lon: self.lon, lat: self.lat, }
  @debug.Repr::Repr(view)
}

///|
fn radians_point(lon : Double, lat : Double) -> LonLat {
  let phase_lon = angle_remainder(lon, 2.0 * @math.PI)
  {
    lon: positive_phase(phase_lon, 2.0 * @math.PI),
    lat,
    phase_lon,
    lon_deg: None,
    lat_deg: None,
    ring_count: 0,
  }
}

///|
pub extend LonLat with Eq::{equal, not_equal}

///|
pub extend LonLat with @debug.Debug::{to_repr}

///|
/// Unit Cartesian vector. Construction rejects zero and nonfinite input.
pub struct Vector {
  // Retain immutable angular input only for direct round trips. atan2(sin,
  // cos) cannot recover the input unit or the side of a shared edge.
  priv origin : LonLat?
  x : Double
  y : Double
  z : Double
}

///|
pub impl Eq for Vector with fn equal(a, b) {
  a.x == b.x && a.y == b.y && a.z == b.z
}

///|
pub impl @debug.Debug for Vector with fn to_repr(self) {
  let v : VectorView = { x: self.x, y: self.y, z: self.z, }
  @debug.Repr::Repr(v)
}

///|
#derive(Debug)
priv struct VectorView {
  x : Double
  y : Double
  z : Double
}

///|
pub extend Vector with Eq::{equal, not_equal}

///|
pub extend Vector with @debug.Debug::{to_repr}

///|
fn finite(x : Double) -> Bool {
  x == x && x != @double.infinity && x != @double.neg_infinity
}

///|
fn clamp(x : Double, lo : Double, hi : Double) -> Double {
  if x < lo {
    lo
  } else if x > hi {
    hi
  } else {
    x
  }
}

///|
fn wrap_angle(value : Double, period : Double) -> Double {
  positive_phase(angle_remainder(value, period), period)
}

///|
fn angle_remainder(value : Double, period : Double) -> Double {
  // Repeatedly subtracting a binary64 approximation of one turn drifts
  // by whole pixels for large radian inputs. The trigonometric functions
  // have full argument reduction. Keep ordinary turns (and integral
  // degree periods of any size) on the exact remainder path.
  if period == 2.0 * @math.PI && value.abs() > 16.0 * period {
    @math.atan2(@math.sin(value), @math.cos(value))
  } else {
    value % period
  }
}

///|
fn positive_phase(r : Double, period : Double) -> Double {
  let y = if r < 0.0 { r + period } else { r }
  // Keep an inexact western approach on the west side of the seam.
  // Exact negative multiples have a zero remainder, not a rounded turn.
  if y >= period {
    (period.reinterpret_as_int64() - 1L).reinterpret_as_double()
  } else if y == 0.0 {
    0.0
  } else {
    y
  }
}

///|
// 1 - cos(colatitude) = r²/(3 n²). Inverting the half-angle keeps
// subpixel distances even when the cosine would round to exactly one.
fn polar_latitude(r : Double, n : Double, north : Bool) -> Double {
  let colat = 2.0 * @math.asin(r / (6.0.sqrt() * n))
  if north {
    @math.PI / 2.0 - colat
  } else {
    colat - @math.PI / 2.0
  }
}

///|
fn wrap_longitude(lon : Double) -> Double {
  wrap_angle(lon, 2.0 * @math.PI)
}

///|
fn deg_to_rad(degrees : Double) -> Double {
  degrees * (@math.PI / 180.0)
}

///|
pub fn LonLat::new(lon : Double, lat : Double) -> LonLat raise HealpixError {
  if !finite(lon) || !finite(lat) || lat.abs() > @math.PI / 2.0 {
    raise InvalidAngle
  }
  radians_point(lon, lat)
}

///|
pub fn LonLat::degrees(lon : Double, lat : Double) -> LonLat raise HealpixError {
  if !finite(lon) || !finite(lat) || lat.abs() > 90.0 {
    raise InvalidAngle
  }
  // Reduce an exactly recoverable decimal once, before deriving any
  // public angle, vector, tree bound or polygon edge. A second binary
  // remainder on the unreduced input could point outside its own cone.
  let phase = match degree_units(lon) {
    Some(n) => principal_phase(n, 180000000000.0) / 1.0e9
    None => lon
  }
  let x = canonical_degrees(phase)
  {
    lon: deg_to_rad(x),
    lat: deg_to_rad(lat),
    phase_lon: deg_to_rad(phase % 360.0),
    lon_deg: Some(phase),
    lat_deg: Some(lat),
    ring_count: 0,
  }
}

///|
pub fn LonLat::longitude(self : LonLat) -> Double {
  self.lon
}

///|
pub fn LonLat::latitude(self : LonLat) -> Double {
  self.lat
}

///|
pub fn LonLat::longitude_degrees(self : LonLat) -> Double {
  match self.lon_deg {
    Some(x) => canonical_degrees(x)
    None => self.lon * 180.0 / @math.PI
  }
}

///|
// A degree boundary obtained from a center must denote the very same knot
// in the public getter, box filters, interpolation and center lookups.
fn published_latitude(lat : Double, degrees : Double?) -> Double {
  degrees.unwrap_or(lat * 180.0 / @math.PI)
}

///|
pub fn LonLat::latitude_degrees(self : LonLat) -> Double {
  published_latitude(self.lat, self.lat_deg)
}

///|
pub fn LonLat::vector(self : LonLat) -> Vector {
  if self.lat == @math.PI / 2.0 {
    return { origin: Some(self), x: 0.0, y: 0.0, z: 1.0, }
  }
  if self.lat == -@math.PI / 2.0 {
    return { origin: Some(self), x: 0.0, y: 0.0, z: -1.0, }
  }
  let c = @math.cos(self.lat)
  {
    origin: Some(self),
    x: c * @math.cos(self.phase_lon),
    y: c * @math.sin(self.phase_lon),
    z: @math.sin(self.lat),
  }
}

///|
pub fn Vector::new(
  x : Double,
  y : Double,
  z : Double,
) -> Vector raise HealpixError {
  if !finite(x) || !finite(y) || !finite(z) {
    raise InvalidVector
  }
  let scale = x.abs().max(y.abs()).max(z.abs())
  if scale == 0.0 {
    raise InvalidVector
  }
  let a = x / scale
  let b = y / scale
  let c = z / scale
  let norm = (a * a + b * b + c * c).sqrt()
  { origin: None, x: a / norm, y: b / norm, z: c / norm, }
}

///|
pub fn Vector::components(self : Vector) -> (Double, Double, Double) {
  (self.x, self.y, self.z)
}

///|
pub fn Vector::lonlat(self : Vector) -> LonLat {
  if self.origin is Some(p) {
    return p
  }
  radians_point(
    @math.atan2(self.y, self.x),
    @math.atan2(self.z, @math.hypot(self.x, self.y)),
  )
}

///|
pub fn Vector::dot(self : Vector, other : Vector) -> Double {
  clamp(self.x * other.x + self.y * other.y + self.z * other.z, -1.0, 1.0)
}

///|
/// atan2(cross length, dot) remains stable for small and antipodal angles.
pub fn Vector::separation(self : Vector, other : Vector) -> Double {
  let x = self.y * other.z - self.z * other.y
  let y = self.z * other.x - self.x * other.z
  let z = self.x * other.y - self.y * other.x
  @math.atan2(@math.hypot(@math.hypot(x, y), z), self.dot(other))
}

///|
fn canonical_degrees(x : Double) -> Double {
  if x >= 0.0 && x < 360.0 {
    x
  } else {
    positive_phase(degree_on_branch(x, false), 360.0)
  }
}

///|
// A polar ring has rational center longitudes. Perform quadrant rotations
// on integer phases, not by adding 90 degrees to the rounded center.
fn rotated_center(a : LonLat, b : LonLat, turns : Int32) -> Bool {
  let count = a.ring_count
  if count == 0 {
    return false
  }
  let phase = @math.round(a.longitude_degrees() * count.to_double() / 180.0).to_int()
  let rotated = modulo(phase + turns * (count / 2), 2 * count)
  let degrees = rotated.to_double() * 180.0 / count.to_double()
  match b.lon_deg {
    Some(x) => equal_phase(x % 360.0, degrees, 180.0)
    None => equal_phase(b.phase_lon, deg_to_rad(degrees), @math.PI)
  }
}

///|
// Only for ambiguous rotations of reloaded radians: find a degree value
// whose projection reproduces every bit, including wrapped decimal inputs.
// Stop while a whole turn still fits exactly in the scaled integer domain.
fn degree_preimage(lon : Double) -> Double? {
  let x = lon / (@math.PI / 180.0)
  let mut scale = 1.0
  while 720.0 * scale < 9007199254740992.0 {
    for shift in [0.0, 360.0, -360.0] {
      let candidate = @math.round((x + shift) * scale) / scale
      if deg_to_rad(canonical_degrees(candidate)) == lon {
        return Some(candidate)
      }
    }
    scale *= 10.0
  }
  None
}

///|
fn point_degrees(p : LonLat) -> Double? {
  if p.lon_deg is Some(x) {
    return Some(x)
  }
  if p.phase_lon < 0.0 {
    return match degree_preimage(-p.phase_lon) {
      Some(x) if x >= 0.0 && x < 360.0 => Some(-x)
      _ => None
    }
  }
  degree_preimage(p.lon)
}

///|
// The input is a signed remainder. The subtraction in either branch
// is exact because the operands differ by at most a factor of two.
fn principal_phase(remainder : Double, half : Double) -> Double {
  if remainder > half {
    remainder - 2.0 * half
  } else if remainder < -half {
    remainder + 2.0 * half
  } else {
    remainder
  }
}

///|
// Compute |y-x|-step by subtracting from the larger magnitude first.
// This preserves the sign even for an endpoint just west of zero and
// another at exactly half a turn. The same expression works both ways.
fn phase_residual(x : Double, y : Double, step : Double) -> Double {
  let large = x.abs().max(y.abs())
  let small = x.abs().min(y.abs())
  if (x < 0.0) == (y < 0.0) {
    large - step - small
  } else {
    large - step + small
  }
}

///|
fn rotation_residual(x : Double, y : Double, quarter : Double) -> Double {
  phase_residual(x, y, @math.round((x - y).abs() / quarter) * quarter)
}

///|
// If the larger endpoint is exactly 181 and the smaller one is just
// below 1, subtracting them (or adding 180 to the latter) can round away
// the tilt. Compare the small endpoint to the residual instead. Two
// decimal inputs may also specify an exact rotation in their input unit;
// require both to round-trip on the same integer scale before accepting.
fn degree_rotation(u : Double, v : Double, turns : Int32) -> Bool {
  let x = principal_phase(u % 360.0, 180.0)
  let y = principal_phase(v % 360.0, 180.0)
  let step = turns.abs().to_double() * 90.0
  let residual = rotation_residual(x, y, 90.0)
  if residual == 0.0 {
    return true
  }
  if residual.abs() > 1.0e-12 || u.abs() > 720.0 || v.abs() > 720.0 {
    return false
  }
  let mut scale = 1.0
  while 720.0 * scale < 9007199254740992.0 {
    let a = @math.round(u * scale)
    let b = @math.round(v * scale)
    if a / scale == u && b / scale == v {
      let diff = (a - b).abs() % (360.0 * scale)
      return diff == step * scale || diff == (360.0 - step) * scale
    }
    scale *= 10.0
  }
  false
}

///|
fn exact_rotation(a : LonLat, b : LonLat, turns : Int32) -> Bool {
  if a.ring_count != 0 || b.ring_count != 0 {
    return rotated_center(a, b, turns) || rotated_center(b, a, -turns)
  }
  match (a.lon_deg, b.lon_deg) {
    (Some(u), Some(v)) => degree_rotation(u, v, turns)
    _ => {
      let x = principal_phase(a.phase_lon, @math.PI)
      let y = principal_phase(b.phase_lon, @math.PI)
      let residual = rotation_residual(x, y, @math.PI / 2.0)
      if residual == 0.0 {
        return true
      }
      if residual.abs() > 1.0e-14 {
        return false
      }
      match (point_degrees(a), point_degrees(b)) {
        (Some(u), Some(v)) => degree_rotation(u, v, turns)
        _ => false
      }
    }
  }
}

///|
// Both inputs are signed remainders. Adding a turn to a negative angle
// can merge adjacent values, even if only one input needs wrapping.
// Reduce towards zero instead, identifying the two exact half turns.
fn equal_phase(a : Double, b : Double, half : Double) -> Bool {
  let x = principal_phase(a, half)
  let y = principal_phase(b, half)
  x == y || (x.abs() == half && y.abs() == half)
}

///|
// Reduce multi-turn decimals before rounding the remainder. Below 2^22
// the scaled magnitude stays below 2^52, with sub-unit spacing.
fn degree_units(d : Double) -> Double? {
  if d.abs() < 4194304.0 {
    let n = @math.round(d * 1.0e9)
    if n / 1.0e9 == d {
      return Some(n % 360000000000.0)
    }
  }
  None
}

///|
// A degree input can be projected directly on either side of the seam.
// Match the sign of the supplied radian instead of projecting first and
// then adding 2*pi. Never shift through a turn that loses the low bits of
// the original degree value (e.g. a tiny negative longitude).
fn degree_on_branch(d : Double, negative : Bool) -> Double {
  let step = if negative { -360.0 } else { 360.0 }
  if degree_units(d) is Some(rem) {
    let value = if rem == 0.0 || (rem < 0.0) == negative {
      rem
    } else {
      rem + step * 1.0e9
    }
    return value / 1.0e9
  }
  let u = d % 360.0
  if u == 0.0 || (u < 0.0) == negative {
    return u
  }
  let v = u + step
  if v - step == u {
    v
  } else {
    u
  }
}

///|
fn mixed_meridian(degrees : Double, radians : Double) -> Bool {
  let projected = deg_to_rad(degree_on_branch(degrees, radians < 0.0))
  equal_phase(projected, radians, @math.PI)
}

///|
// Give a degree input a single radian image for zero-distance tests.
// Choosing the sign of the conversion from the *other* argument would
// connect distinct binary64 radians via an intermediate degree value.
// Keep the negative branch only when wrapping would lose input bits.
fn meridian_radians(p : LonLat) -> Double {
  match p.lon_deg {
    Some(d) => deg_to_rad(degree_on_branch(d, false))
    None => p.phase_lon
  }
}

///|
// A rounded radian can have two adjacent degree preimages. Pick just
// one. Prefer an exact decimal projection, then a published ring center
// (phase * 180/count), then the inverse conversion. Continued fractions
// recover the possible ring ratio without searching all 32768 counts.
// An approximation is never accepted: the projection must match exactly.
fn longitude_preimage(r : Double) -> Double {
  if decimal_angle(r, None) is Some(d) {
    return d
  }
  let d = r / (@math.PI / 180.0)
  if r == 0.0 {
    return 0.0
  }
  let mut x = r.abs() / @math.PI
  let mut prev = 0.0
  let mut q = 1.0
  while q <= 32768.0 {
    let candidate = @math.round(d / 180.0 * q) * 180.0 / q
    if deg_to_rad(candidate) == r {
      return candidate
    }
    let frac = x - @math.floor(x)
    if frac == 0.0 {
      break
    }
    x = 1.0 / frac
    let next = @math.floor(x) * q + prev
    prev = q
    q = next
  }
  d
}

///|
// Only used on an exact mixed projection tie. Retain the offset of an
// adjacent degree that rounded onto the same binary64 radian.
fn meridian_tie(d : Double) -> Double {
  let phase = degree_on_branch(d, false)
  let r = deg_to_rad(phase)
  let positive = r + 2.0 * @math.PI
  let image = if r < 0.0 && positive - 2.0 * @math.PI == r {
    positive
  } else {
    r
  }
  // Compare in the original signed degree domain. Adding 360 can be
  // reversible in binary and still land on a different decimal meridian:
  // -127.99000000000001 + 360 rounds to the public value 232.01.
  let selected = box_degree_phase(longitude_preimage(image))
  let source = box_degree_phase(d)
  if source == selected {
    return 0.0
  }
  let diff = selected - source
  if diff.abs() <= 180.0 {
    return deg_to_rad(diff)
  }
  let residual = phase_residual(source, selected, 360.0)
  deg_to_rad(if diff > 0.0 { residual } else { -residual })
}

///|
// When both degree inputs round-trip exactly through integer nanodegrees,
// subtract on that grid before converting. This preserves decimal cone
// boundaries across a turn without snapping neighbouring binary inputs.
fn nanodegree_delta(a : Double, b : Double) -> Double? {
  if a.abs() > 720.0 || b.abs() > 720.0 {
    return None
  }
  let scale = 1.0e9
  let x = @math.round(a * scale)
  let y = @math.round(b * scale)
  if x / scale == a && y / scale == b {
    Some(x - y)
  } else {
    None
  }
}

///|
// Recover a decimal only if its projection is bit-identical. This is
// deliberately not an angular tolerance: a distinct radian stays distinct.
fn decimal_angle(radians : Double, original : Double?) -> Double? {
  if original is Some(_) {
    return original
  }
  let d = @math.round(radians / (@math.PI / 180.0) * 1.0e9) / 1.0e9
  if deg_to_rad(d) == radians {
    Some(d)
  } else {
    None
  }
}

///|
// Return the signed shortest arc AND its distance from a half-turn.
// Compute the latter independently; subtracting a rounded arc from pi
// loses the tilt of nearly antipodal edges. There is no angular epsilon.
fn longitude_arc(a : LonLat, b : LonLat) -> (Double, Double) {
  let (u, v, half, scale) = match (a.lon_deg, b.lon_deg) {
    // A ring center stores its published positive longitude, while a
    // degree constructor can retain a signed decimal. Use the same
    // per-point key as the mixed-unit inverse projection for both.
    (Some(x), Some(y)) =>
      (box_degree_phase(x), box_degree_phase(y), 180.0, @math.PI / 180.0)
    _ => (meridian_radians(a), meridian_radians(b), @math.PI, 1.0)
  }
  let x = principal_phase(u, half)
  let y = principal_phase(v, half)
  if equal_phase(u, v, half) {
    let difference = match (a.lon_deg, b.lon_deg) {
      (Some(d), None) => meridian_tie(d)
      (None, Some(d)) => -meridian_tie(d)
      _ => 0.0
    }
    return (difference, @math.PI - difference.abs())
  }
  let turns = @math.round((b.lon - a.lon) / (@math.PI / 2.0)).to_int()
  if turns != 0 && turns.abs() < 4 && exact_rotation(a, b, turns) {
    let reduced = if turns.abs() == 3 { -turns / 3 } else { turns }
    return (
      reduced.to_double() * (@math.PI / 2.0),
      (2 - reduced.abs()).to_double() * (@math.PI / 2.0),
    )
  }
  if decimal_angle(a.phase_lon, a.lon_deg) is Some(da) &&
    decimal_angle(b.phase_lon, b.lon_deg) is Some(db) &&
    nanodegree_delta(db, da) is Some(d) &&
    // Decimal reconstruction can explain a nonzero cone boundary, but
    // cannot establish equality of distinct raw radians. Use a decimal
    // zero only when both endpoints were supplied in degrees.
    (
      d % 360000000000.0 != 0.0 ||
      (a.lon_deg is Some(_) && b.lon_deg is Some(_))
    ) {
    // Reduce before conversion to Double degrees for the wrapped branch.
    let units = d % 360000000000.0
    let arc = principal_phase(units, 180000000000.0)
    return (
      deg_to_rad(arc / 1.0e9),
      deg_to_rad((180000000000.0 - arc.abs()) / 1.0e9),
    )
  }
  let offset = phase_residual(x, y, half)
  let arc = if offset > 0.0 {
    let gap = half - x.abs() + (half - y.abs())
    if x < y {
      -gap
    } else {
      gap
    }
  } else {
    y - x
  }
  (arc * scale, offset.abs() * scale)
}

///|
// All supported grids have their latitude knots on the finest grid.
// A knot, its published degrees and its raw radians must form one class,
// even if converting those degrees back to radians shifts the last bit.
fn mixed_latitude(d : Double, r : Double) -> Double {
  let delta = deg_to_rad(d) - r
  // This cutoff only skips the inverse ring lookup. It never rounds a
  // small nonzero distance to zero; matches below are bit-exact.
  if delta.abs() > 1.0e-14 {
    return delta
  }
  let n = 8192
  let z = @math.sin(r.abs())
  let k = if z > 2.0 / 3.0 {
    6.0.sqrt() * n.to_double() * @math.sin((@math.PI / 2.0 - r.abs()) / 2.0)
  } else {
    n.to_double() * (2.0 - 1.5 * z)
  }
  let index = @math.round(k).to_int()
  if index > 0 {
    // The northern half maps to indices 1..2*n (0 is the pole).
    let finest = try! Grid::new(n)
    let knot = (try! finest.ring_info(index)).latitude
    let lat = if r < 0.0 { -knot } else { knot }
    let degrees = published_latitude(
      lat,
      finest.exact_ring_degrees(index).map(y => if r < 0.0 { -y } else { y }),
    )
    if d == degrees {
      return lat - r
    }
    if r == lat {
      return deg_to_rad(d - degrees)
    }
  }
  if delta == 0.0 {
    deg_to_rad(d - r / (@math.PI / 180.0))
  } else {
    delta
  }
}

///|
fn latitude_offset(a : LonLat, b : LonLat, sum : Bool) -> Double {
  let y = if sum { -b.lat } else { b.lat }
  match (decimal_angle(a.lat, a.lat_deg), decimal_angle(b.lat, b.lat_deg)) {
    (Some(x), Some(y)) => {
      let z = if sum { -y } else { y }
      if nanodegree_delta(x, z) is Some(d) {
        deg_to_rad(d / 1.0e9)
      } else {
        deg_to_rad(x - z)
      }
    }
    (None, Some(d)) => -mixed_latitude(if sum { -d } else { d }, a.lat)
    (Some(d), None) => mixed_latitude(d, y)
    _ => a.lat - y
  }
}

///|
fn latitude_cos(point : LonLat) -> Double {
  match point.lat_deg {
    Some(y) if y.abs() > 45.0 => @math.sin(deg_to_rad(90.0 - y.abs()))
    _ => @math.cos(point.lat)
  }
}

///|
pub fn LonLat::separation(self : LonLat, other : LonLat) -> Double {
  // A pole has no preferred longitude. Keep limiting rings and meridians
  // exact rather than recomputing their distances via three trig products.
  let half_pi = @math.PI / 2.0
  let lat = latitude_offset(self, other, false).abs()
  if self.lat.abs() == half_pi || other.lat.abs() == half_pi {
    return lat
  }
  let (arc, opposite) = longitude_arc(self, other)
  let lon = arc.abs()
  if lon == 0.0 {
    return lat
  }
  if self.lat == 0.0 && other.lat == 0.0 {
    return lon
  }
  if opposite == 0.0 {
    return match
      (
        decimal_angle(self.lat, self.lat_deg),
        decimal_angle(other.lat, other.lat_deg),
      ) {
      // Stay on the same exact decimal grid as latitude_offset until
      // after subtracting the absolute sum from a half turn. A rounded
      // subtraction from 90 degrees can move a source across a closed cone.
      (Some(y), Some(z)) if nanodegree_delta(y, -z) is Some(d) =>
        deg_to_rad((180000000000.0 - d.abs()) / 1.0e9)
      // Add polar distances for points in the same cap. For opposite
      // signs the small quantity is the sum of their latitudes instead.
      (Some(y), Some(z)) if (y < 0.0) == (z < 0.0) =>
        deg_to_rad(90.0 - y.abs() + (90.0 - z.abs()))
      (Some(y), Some(z)) => deg_to_rad(180.0 - (y + z).abs())
      _ => @math.PI - (self.lat + other.lat).abs()
    }
  }
  if lon == half_pi && (self.lat == 0.0 || other.lat == 0.0) {
    return half_pi
  }
  // Compute both half-chords directly. Neither a tiny distance nor its
  // antipodal complement is obtained by subtracting two near-unit vectors.
  let scale = latitude_cos(self).sqrt() * latitude_cos(other).sqrt()
  if lat < 1.0e-8 && lon < 1.0e-8 {
    // At this scale the omitted cubic term is below binary64 roundoff;
    // do not halve subnormal offsets before taking the norm.
    return @math.hypot(lat, scale * lon)
  }
  let near = @math.hypot(@math.sin(lat / 2.0), scale * @math.sin(lon / 2.0))
  let far = @math.hypot(
    @math.sin(latitude_offset(self, other, true) / 2.0),
    scale * @math.sin(opposite / 2.0),
  )
  2.0 * @math.atan2(near, far)
}
