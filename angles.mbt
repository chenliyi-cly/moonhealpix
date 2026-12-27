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
  let base : LonLat = {
    lon: positive_phase(phase_lon, 2.0 * @math.PI),
    lat,
    phase_lon,
    // Preserve *only* exact public decimal projections. All consumers,
    // including face ownership and box endpoints, must see the same
    // input unit for coordinates identified by coord_key.
    lon_deg: match coord_key(phase_lon, None, true) {
      (true, d) => Some(d)
      _ => None
    },
    lat_deg: decimal_angle(lat, None),
    ring_count: 0,
  }
  // Longitude is independent of latitude. Recover the unique rational
  // HEALPix meridian also off its own latitude ring, but never infer a
  // positive meridian by rounding a signed western neighbour through 2π.
  // A signed fraction may have two degree preimages. Use the same
  // rational one as meridian_tie, only when it reproduces this branch
  // exactly and has no conflicting positive or decimal representation.
  let exact = if base.lon_deg is None &&
    rational_meridian(phase_lon) is Some(d) &&
    (
      phase_lon >= 0.0 ||
      (
        degree_units(d) is None &&
        degree_on_branch(d, false) == d &&
        meridian_tie(d, phase_lon) == 0.0
      )
    ) {
    { ..base, lon_deg: Some(d), }
  } else {
    base
  }
  // A negative input without an exact degree key is not a reload:
  // even a reversible 2*pi shift may land on the positive image of a
  // different signed meridian. Preserve its original side of the cut.
  if phase_lon < 0.0 && exact.lon_deg is None {
    exact
  } else {
    restore_knot(exact)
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
  let base : LonLat = {
    lon: deg_to_rad(x),
    lat: deg_to_rad(lat),
    phase_lon: deg_to_rad(phase % 360.0),
    lon_deg: Some(phase),
    lat_deg: Some(lat),
    ring_count: 0,
  }
  restore_knot(base)
}

///|
fn restore_knot(base : LonLat) -> LonLat {
  // A published ring latitude belongs to the same knot at every
  // longitude. Converting it again may move it one radian ULP, changing
  // an exact mask, interpolation or a child pixel on a finer grid.
  let projected = knot_point(base)
  if projected.ring_count != 0 && projected.lon == base.lon {
    { ..projected, ring_count: 0, }
  } else {
    { ..base, lat: projected.lat, lat_deg: projected.lat_deg, }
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
// Invert the same conversion used by the degree constructor. Multiplying
// by 180 and then dividing by pi can identify a second, adjacent degree
// as well. A published ring knot always takes priority over the inverse.
fn reversible_latitude(lat : Double) -> Double? {
  let d = lat / (@math.PI / 180.0)
  if deg_to_rad(d) == lat && mixed_latitude(d, lat) == 0.0 {
    Some(d)
  } else {
    None
  }
}

///|
pub fn LonLat::latitude_degrees(self : LonLat) -> Double {
  if self.lat_deg is None &&
    self.ring_count == 0 &&
    reversible_latitude(self.lat) is Some(d) {
    d
  } else {
    published_latitude(self.lat, self.lat_deg)
  }
}

///|
pub fn LonLat::vector(self : LonLat) -> Vector {
  if self.lat == @math.PI / 2.0 {
    return { origin: Some(self), x: 0.0, y: 0.0, z: 1.0, }
  }
  if self.lat == -@math.PI / 2.0 {
    return { origin: Some(self), x: 0.0, y: 0.0, z: -1.0, }
  }
  let direction = raw_meridian(metric_point(self))
  let c = latitude_cos(direction)
  {
    origin: Some(self),
    x: c * @math.cos(direction.phase_lon),
    y: c * @math.sin(direction.phase_lon),
    z: @math.sin(direction.lat),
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
  // Only the documented integer nanodegree grid has decimal
  // semantics. Finer decimal guesses can turn adjacent binary degree
  // operands into an exact rotation and erase a real edge tilt.
  if nanodegree_delta(u, v) is Some(n) {
    let diff = n.abs() % 360000000000.0
    return diff == step * 1.0e9 || diff == (360.0 - step) * 1.0e9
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
      // Subtracting rounded radians can make an adjacent degree value
      // look exactly a half turn away. Demand a real inverse in mixed units.
      if residual == 0.0 && a.lon_deg is None && b.lon_deg is None {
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
  rational_meridian(r).unwrap_or(r / (@math.PI / 180.0))
}

///|
fn rational_meridian(r : Double) -> Double? {
  if r == 0.0 {
    return Some(0.0)
  }
  let d = r / (@math.PI / 180.0)
  let mut x = r.abs() / @math.PI
  let mut prev = 0.0
  let mut q = 1.0
  while q <= 32768.0 {
    let candidate = @math.round(d / 180.0 * q) * 180.0 / q
    if deg_to_rad(candidate) == r {
      return Some(candidate)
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
  None
}

///|
// Only used on an exact mixed projection tie. Retain the offset of an
// adjacent degree that rounded onto the same binary64 radian.
fn meridian_tie(d : Double, raw : Double) -> Double {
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
    // The inverse of a dyadic radian grid vertex can be the degree
    // immediately beside the vertex. Do not identify that neighbour
    // with the edge through its rounded public projection.
    if raw == grid_meridian(raw) {
      let grid = grid_quadrants(raw) * 90.0
      let offset = grid - degree_on_branch(d, raw < 0.0)
      if offset != 0.0 && offset.abs() < 180.0 {
        return deg_to_rad(offset)
      }
    }
    if raw < 0.0 && image >= 0.0 {
      // A signed radian still on the native path did not match the
      // signed projection. A rounded full turn alone is not an exact
      // inverse. Preserve its side relative to the degree meridian.
      let west = edge_sum(phase, -360.0).times(edge_radians())
      return edge_value(raw).add(west.neg()).hi
    }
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
// Keep the low word of each operand until after removing full or half
// turns. This is shared by narrow equatorial cones and polygon edges.
fn precise_arc(a : LonLat, b : LonLat) -> (Double, Double) {
  fn longitude(p : LonLat) -> EdgeValue {
    match p.lon_deg {
      Some(x) => degree_radians_exact(x % 360.0)
      None => edge_value(p.phase_lon)
    }
  }
  let delta = longitude(b).add(longitude(a).neg())
  let k = @math.round(delta.hi / @math.PI)
  let pi : EdgeValue = { hi: @math.PI, lo: 1.2246467991473532e-16, }
  let r = delta.add(pi.times(edge_value(-k))).hi
  if k.to_int() % 2 == 0 {
    (r, @math.PI - r.abs())
  } else {
    (if r > 0.0 { r - @math.PI } else { r + @math.PI }, r.abs())
  }
}

///|
// Return the signed shortest arc AND its distance from a half-turn.
// Compute the latter independently; subtracting a rounded arc from pi
// loses the tilt of nearly antipodal edges. There is no angular epsilon.
fn longitude_arc(a : LonLat, b : LonLat) -> (Double, Double) {
  // Use integer half-steps before taking the difference. Even two knots
  // on the same ring may use different denominators after reloading at
  // the finest resolution. The cross products fit exactly in binary64.
  if a.ring_count != 0 || b.ring_count != 0 {
    let common = a.ring_count.max(b.ring_count)
    let m = (if a.ring_count == 0 { common } else { a.ring_count }).to_double()
    let n = (if b.ring_count == 0 { common } else { b.ring_count }).to_double()
    let i = @math.round(a.longitude_degrees() * m / 180.0)
    let j = @math.round(b.longitude_degrees() * n / 180.0)
    // A query center off this latitude can still be on a published
    // meridian. Require the exact input key, not just a rounded phase.
    fn matches(p : LonLat, k : Double, count : Double) -> Bool {
      if p.ring_count != 0 {
        return true
      }
      let d = k * 180.0 / count
      match p.lon_deg {
        Some(x) => box_degree_phase(x) == box_degree_phase(d)
        None => p.phase_lon == deg_to_rad(d)
      }
    }
    if matches(a, i, m) && matches(b, j, n) {
      let half = m * n
      let arc = principal_phase(j * m - i * n, half)
      return (
        deg_to_rad(arc * 180.0 / half),
        deg_to_rad((half - arc.abs()) * 180.0 / half),
      )
    }
  }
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
      (Some(d), None) => meridian_tie(d, b.phase_lon)
      (None, Some(d)) => -meridian_tie(d, a.phase_lon)
      (None, None) if u != v => {
        // A reversible binary turn can take a grid meridian to a
        // neighbour on the other branch. Compare the two offsets from
        // that meridian, not the rounded principal phases.
        let du = u - grid_meridian(u)
        let dv = v - grid_meridian(v)
        if du == 0.0 || dv == 0.0 {
          dv - du
        } else if changes_meridian_order(u.min(v), u.max(v)) {
          // The signed operands are separated by binary64 2*pi, not
          // an exact turn. Preserve its low word across the cut.
          if u < v {
            -2.4492935982947064e-16
          } else {
            2.4492935982947064e-16
          }
        } else {
          0.0
        }
      }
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
  if a.lon_deg is Some(_) && b.lon_deg is Some(_) {
    // Keep the low word of the subtraction through the conversion. For
    // example, rounding 1 - 1/3 to degrees first can exclude a point
    // on a closed 2/3-degree cone by one radian ULP.
    let diff = edge_sum(y, -x)
    let arc = if offset > 0.0 {
      diff.add(edge_value(if x < y { -360.0 } else { 360.0 }))
    } else {
      diff
    }
    return (arc.times(edge_radians()).hi, offset.abs() * scale)
  }
  if (a.lon_deg is Some(_) || b.lon_deg is Some(_)) &&
    (x - y).abs().min(2.0 * half - (x - y).abs()) <= 0.01 {
    return precise_arc(a, b)
  }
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
// Published dyadic half-steps are rounded independently on each side
// of the seam. A shift through 2*pi must not change exact membership.
fn grid_quadrants(r : Double) -> Double {
  @math.round(r / (@math.PI / 2.0) * 16384.0) / 16384.0
}

///|
fn grid_meridian(r : Double) -> Double {
  grid_quadrants(r) * (@math.PI / 2.0)
}

///|
// A reversible binary turn need not preserve the side of a decimal
// cut. Compare the two projections of the nearest nanodegree before
// treating a signed radian as a reload of the positive one.
fn changes_meridian_order(west : Double, east : Double) -> Bool {
  let scale = @math.PI / 180.0
  let n = @math.round(west / scale * 1.0e9)
  if (west < deg_to_rad(n / 1.0e9)) !=
    (east < deg_to_rad((n + 360000000000.0) / 1.0e9)) {
    return true
  }
  // A turn to a coarser branch must not move the inverse past
  // either immediate neighbour in the original signed coordinate.
  let bits = west.reinterpret_as_int64()
  let before = (bits + 1L).reinterpret_as_double()
  let after = (bits - 1L).reinterpret_as_double()
  let d = east / scale - 360.0
  // At a rounded tie also check the forward projections. A cut at d
  // must be open to the west and the next cut must still exclude it.
  if d >= 0.0 {
    return true
  }
  let adjacent = (d.reinterpret_as_int64() - 1L).reinterpret_as_double()
  d < before / scale ||
  d > after / scale ||
  deg_to_rad(d) > after ||
  deg_to_rad(adjacent) <= before
}

///|
// Map a signed raw remainder to the same raw representative as a full
// turn alias only if the turn is exactly reversible and its positive
// image is not already assigned to a published or decimal meridian.
fn raw_meridian(p : LonLat) -> LonLat {
  if p.lon_deg is None &&
    p.phase_lon < 0.0 &&
    p.lon - 2.0 * @math.PI == p.phase_lon &&
    (p.phase_lon == grid_meridian(p.phase_lon)) ==
    (p.lon == grid_meridian(p.lon)) &&
    (
      p.lon == grid_meridian(p.lon) ||
      !changes_meridian_order(p.phase_lon, p.lon)
    ) &&
    decimal_angle(p.lon, None) is None &&
    rational_meridian(p.lon) is None {
    { ..p, phase_lon: p.lon, }
  } else {
    p
  }
}

///|
// Recover the selected inverse for partition decisions and signed
// dyadic knots. Keep near-antipodal polygon operands in their own unit.
fn partition_meridian(point : LonLat) -> LonLat {
  let p = raw_meridian(point)
  if p.lon_deg is Some(_) {
    return p
  }
  let r = p.phase_lon
  let d = r / (@math.PI / 180.0)
  if deg_to_rad(d) == r &&
    degree_on_branch(box_degree_phase(d), false) == d &&
    meridian_tie(d, r) == 0.0 {
    { ..p, lon_deg: Some(d), }
  } else {
    p
  }
}

///|
// Geometry uses one representative per direction, independent of the other
// endpoint. Infer a ring from latitude, but accept it only on an exact
// match to its published value in the input unit. All coarser latitude
// rings occur on the finest grid. Never use a tolerance to snap a source.
fn metric_point(p : LonLat) -> LonLat {
  let a = knot_point(p)
  if a.ring_count != 0 {
    return a
  }
  // Outside the decimal and published meridian grids, the selected
  // inverse denotes the raw radian, not a second high-precision edge.
  // Only use the inverse when the conversion is exactly reversible.
  let b = match a.lon_deg {
    Some(d) if degree_units(d) is None => {
      let x = degree_on_branch(d, false)
      let r = deg_to_rad(x)
      if (r < 0.0 || rational_meridian(r) is None) &&
        decimal_angle(r, None) is None &&
        longitude_preimage(r) == x &&
        box_degree_phase(x) == d &&
        meridian_tie(d, r) == 0.0 {
        {
          ..a,
          lon: positive_phase(r, 2.0 * @math.PI),
          phase_lon: r,
          lon_deg: None,
        }
      } else {
        a
      }
    }
    _ => a
  }
  match b.lat_deg {
    Some(y) if degree_units(y) is None &&
      b.lat / (@math.PI / 180.0) == y &&
      decimal_angle(b.lat, None) is None &&
      mixed_latitude(y, b.lat) == 0.0 => { ..b, lat_deg: None, }
    _ => b
  }
}

///|
fn knot_point(p : LonLat) -> LonLat {
  if p.ring_count != 0 {
    return p
  }
  // The constructor has already checked the signed and public phases.
  // Repeating the projection after a turn would discard a signed ULP.
  let lon_deg = p.lon_deg
  let lat_deg = decimal_angle(p.lat, p.lat_deg)
  // Use the same branch even when the original unit was radians. This
  // keeps a vector and the low part of a polygon edge independent of
  // which of two exactly equivalent inputs the caller supplied.
  let base = match lon_deg {
    Some(d) => {
      let phase = box_degree_phase(d)
      { ..p, phase_lon: deg_to_rad(phase), lon_deg: Some(phase), lat_deg, }
    }
    None => { ..p, lat_deg, }
  }
  let n = 8192
  let r = nearest_ring(p.lat)
  if r < 1 || r > 2 * n {
    return base
  }
  let finest = try! Grid::new(n)
  let number = if p.lat < 0.0 { 4 * n - r } else { r }
  let ring = try! finest.ring_info(number)
  let exact = finest.exact_ring_degrees(number)
  let same = match p.lat_deg {
    Some(d) => published_latitude(ring.latitude, exact) == d
    None => p.lat == ring.latitude
  }
  if !same {
    return base
  }
  let knot = { ..base, lat: ring.latitude, lat_deg: exact, }
  // A coarse center longitude is an integer multiple of half a fine
  // step. The same denominator works for all its quadrant rotations.
  let count = ring.count.to_double()
  let phase = @math.round(p.lon / @math.PI * count)
  let d = phase * 180.0 / count
  let x = deg_to_rad(d)
  let same_lon = match lon_deg {
    Some(u) => box_degree_phase(u) == box_degree_phase(d)
    None => p.phase_lon == x
  }
  if !same_lon || phase >= 2.0 * count {
    return knot
  }
  { ..knot, lon: x, phase_lon: x, lon_deg: Some(d), ring_count: ring.count, }
}

///|
fn nearest_ring(lat : Double) -> Int32 {
  let n = 8192.0
  let z = @math.sin(lat.abs())
  let k = if z > 2.0 / 3.0 {
    6.0.sqrt() * n * @math.sin((@math.PI / 2.0 - lat.abs()) / 2.0)
  } else {
    n * (2.0 - 1.5 * z)
  }
  let i = @math.round(k)
  // Skip a costly inverse lookup away from integer candidates. Even at
  // nside 8192 this is only a prefilter; acceptance uses exact equality.
  if (k - i).abs() > 1.0e-7 {
    0
  } else {
    i.to_int()
  }
}

///|
// A short meridian arc and the tilt of a near-antipodal edge use the
// same residual. Subtract the actual radian before rounding a degree
// conversion. In particular, two separately rounded colatitudes lose
// this residual even well away from the pole.
fn degree_radians_exact(d : Double) -> EdgeValue {
  let degrees = match degree_units(d) {
    Some(n) => edge_value(n).divide(1.0e9)
    None => edge_value(d)
  }
  degrees.times(edge_radians())
}

///|
// A closed polar disc through a published ring is specified in the
// grid's own binary radians. Other inputs retain the low word of pi/2.
fn radian_colatitude(r : Double) -> Double {
  let k = nearest_ring(r)
  if k > 0 && (try! (try! Grid::new(8192)).ring_info(k)).latitude == r.abs() {
    @math.PI / 2.0 - r
  } else {
    degree_radians_exact(90.0).add(edge_value(-r)).hi
  }
}

///|
// All supported grids have their latitude knots on the finest grid.
// A knot, its published degrees and its raw radians must form one class,
// even if converting those degrees back to radians shifts the last bit.
fn mixed_latitude(d : Double, r : Double) -> Double {
  if d.abs() == 90.0 {
    return if d > 0.0 { radian_colatitude(r) } else { -radian_colatitude(-r) }
  }
  let delta = deg_to_rad(d) - r
  // This cutoff only skips the inverse ring lookup. It never rounds a
  // small nonzero distance to zero; matches below are bit-exact.
  if delta.abs() > 1.0e-14 {
    return degree_radians_exact(d).add(edge_value(-r)).hi
  }
  let n = 8192
  let index = nearest_ring(r)
  if index > 0 {
    // The northern half maps to indices 1..2*n (0 is the pole).
    let finest = try! Grid::new(n)
    let knot = (try! finest.ring_info(index)).latitude
    let lat = if r < 0.0 { -knot } else { knot }
    let degrees = published_latitude(
      lat,
      finest.exact_ring_degrees(index).map(y => if r < 0.0 { -y } else { y }),
    )
    if d == degrees && (r == lat || delta == 0.0) {
      return lat - r
    }
    if r == lat {
      return deg_to_rad(d - degrees)
    }
  }
  if delta == 0.0 {
    deg_to_rad(d - r / (@math.PI / 180.0))
  } else {
    degree_radians_exact(d).add(edge_value(-r)).hi
  }
}

///|
fn latitude_offset(a : LonLat, b : LonLat, sum : Bool) -> Double {
  let y = if sum { -b.lat } else { b.lat }
  let x_deg = decimal_angle(a.lat, a.lat_deg)
  let y_deg = decimal_angle(b.lat, b.lat_deg)
  match (x_deg, y_deg) {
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
// Use the same polar distance as latitude_offset. Subtracting a binary
// approximation of a nanodegree latitude directly from 90 loses several
// significant digits, changing even the side of a nearly antipodal edge.
fn polar_offset(p : LonLat) -> Double {
  match p.lat_deg {
    Some(y) =>
      match nanodegree_delta(90.0, y.abs()) {
        Some(d) => deg_to_rad(d / 1.0e9)
        None => deg_to_rad(90.0 - y.abs())
      }
    None => radian_colatitude(p.lat.abs())
  }
}

///|
fn latitude_cos(point : LonLat) -> Double {
  if point.lat.abs() > @math.PI / 4.0 {
    @math.sin(polar_offset(point))
  } else {
    @math.cos(point.lat)
  }
}

///|
// When both components can be subnormal, conversion to radians must
// follow rescaling. Rounding each component first can erase a nonzero
// diagonal. Outside the origin retain the existing signed arc (including
// its wrap and exact meridian handling).
fn scaled_tiny_offset(
  a : Double,
  ad : Double?,
  b : Double,
  bd : Double?,
  offset : Double,
  factor : Double,
) -> Double {
  if a.abs() > 1.0e-280 || b.abs() > 1.0e-280 {
    return offset * factor
  }
  match (ad, bd) {
    (Some(x), Some(y)) => deg_to_rad((x - y) * factor)
    (Some(x), None) => deg_to_rad(x * factor) - b * factor
    (None, Some(y)) => a * factor - deg_to_rad(y * factor)
    _ => (a - b) * factor
  }
}

///|
pub fn LonLat::separation(self : LonLat, other : LonLat) -> Double {
  let self = raw_meridian(metric_point(self))
  let other = raw_meridian(metric_point(other))
  // A pole has no preferred longitude. Keep limiting rings and meridians
  // exact rather than recomputing their distances via three trig products.
  let half_pi = @math.PI / 2.0
  let lat = latitude_offset(self, other, false).abs()
  if self.lat.abs() == half_pi || other.lat.abs() == half_pi {
    return lat
  }
  let (arc, opposite) = longitude_arc(self, other)
  let lon = arc.abs()
  if lat < 1.0e-300 && lon < 1.0e-300 {
    let k = 1.3407807929942597e154 // 2^512
    let dx = scaled_tiny_offset(
      self.phase_lon,
      self.lon_deg,
      other.phase_lon,
      other.lon_deg,
      lon,
      k,
    )
    let dy = scaled_tiny_offset(
      self.lat,
      self.lat_deg,
      other.lat,
      other.lat_deg,
      lat,
      k,
    )
    return @math.hypot(dx * latitude_cos(self), dy) / k
  }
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
      _ if (self.lat < 0.0) == (other.lat < 0.0) =>
        polar_offset(self) + polar_offset(other)
      _ => @math.PI - (self.lat + other.lat).abs()
    }
  }
  if lon == half_pi {
    if self.lat == 0.0 || other.lat == 0.0 {
      return half_pi
    }
    // Orthogonal meridians: only the axial components contribute to
    // the dot product. Avoid the two rounded square roots of cos(lat).
    // Near either end of acos use a directly evaluated cross product.
    // For complementary absolute latitudes, sin(a) sin(b) is
    // cos(|a|-|b|)/2 in magnitude. This also keeps both signs of
    // the 60/120 degree case exact before the inverse cosine.
    let same = (self.lat < 0.0) == (other.lat < 0.0)
    let dot = if latitude_offset(self, other, same).abs() == half_pi {
      (if same { 0.5 } else { -0.5 }) *
      @math.cos(self.lat.abs() - other.lat.abs())
    } else {
      @math.sin(self.lat) * @math.sin(other.lat)
    }
    if dot.abs() <= 0.75 {
      return @math.acos(dot)
    }
    let x = latitude_cos(self)
    let y = latitude_cos(other)
    let sine = @math.hypot(
      x.max(y),
      y.min(x) * @math.sin(self.lat.abs().min(other.lat.abs())),
    )
    return @math.atan2(sine, dot)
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
