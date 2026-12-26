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
// Coordinate equality and diagnostics are still defined by public radians.
pub impl Eq for LonLat with fn equal(a, b) {
  a.lon == b.lon && a.lat == b.lat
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
#derive(Eq, Debug)
pub struct Vector {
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
  let x = wrap_angle(lon, 360.0)
  {
    lon: deg_to_rad(x),
    lat: deg_to_rad(lat),
    phase_lon: deg_to_rad(lon % 360.0),
    lon_deg: Some(lon),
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
pub fn LonLat::latitude_degrees(self : LonLat) -> Double {
  self.lat_deg.unwrap_or(self.lat * 180.0 / @math.PI)
}

///|
pub fn LonLat::vector(self : LonLat) -> Vector {
  if self.lat == @math.PI / 2.0 {
    return { x: 0.0, y: 0.0, z: 1.0, }
  }
  if self.lat == -@math.PI / 2.0 {
    return { x: 0.0, y: 0.0, z: -1.0, }
  }
  let c = @math.cos(self.lat)
  {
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
  { x: a / norm, y: b / norm, z: c / norm, }
}

///|
pub fn Vector::components(self : Vector) -> (Double, Double, Double) {
  (self.x, self.y, self.z)
}

///|
pub fn Vector::lonlat(self : Vector) -> LonLat {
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
    wrap_angle(x, 360.0)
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
    Some(x) => canonical_degrees(x) == degrees
    None => b.lon == deg_to_rad(degrees)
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
// Wrapping two distinct western phases may produce the same public
// longitude. Compare the unwrapped remainders when on the same branch.
fn same_meridian(a : LonLat, b : LonLat) -> Bool {
  if a.lon != b.lon {
    return false
  }
  if (a.phase_lon < 0.0) != (b.phase_lon < 0.0) {
    return true
  }
  match (a.lon_deg, b.lon_deg) {
    (Some(u), Some(v)) => u % 360.0 == v % 360.0
    _ => a.phase_lon == b.phase_lon
  }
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
// Return the signed shortest arc AND its distance from a half-turn.
// Compute the latter independently; subtracting a rounded arc from pi
// loses the tilt of nearly antipodal edges. There is no angular epsilon.
fn longitude_arc(a : LonLat, b : LonLat) -> (Double, Double) {
  if same_meridian(a, b) {
    return (0.0, @math.PI)
  }
  let (u, v, half, scale) = match (a.lon_deg, b.lon_deg) {
    (Some(x), Some(y)) => (x % 360.0, y % 360.0, 180.0, @math.PI / 180.0)
    _ => (a.phase_lon, b.phase_lon, @math.PI, 1.0)
  }
  let x = principal_phase(u, half)
  let y = principal_phase(v, half)
  let turns = @math.round((b.lon - a.lon) / (@math.PI / 2.0)).to_int()
  if turns != 0 && turns.abs() < 4 && exact_rotation(a, b, turns) {
    let reduced = if turns.abs() == 3 { -turns / 3 } else { turns }
    return (
      reduced.to_double() * (@math.PI / 2.0),
      (2 - reduced.abs()).to_double() * (@math.PI / 2.0),
    )
  }
  if a.lon_deg is Some(da) &&
    b.lon_deg is Some(db) &&
    nanodegree_delta(db, da) is Some(d) {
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
fn latitude_offset(a : LonLat, b : LonLat, sum : Bool) -> Double {
  let y = if sum { -b.lat } else { b.lat }
  match (a.lat_deg, b.lat_deg) {
    (Some(x), Some(y)) => {
      let z = if sum { -y } else { y }
      if nanodegree_delta(x, z) is Some(d) {
        deg_to_rad(d / 1.0e9)
      } else {
        deg_to_rad(x - z)
      }
    }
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
  if self.lat.abs() == half_pi ||
    other.lat.abs() == half_pi ||
    same_meridian(self, other) {
    return lat
  }
  let (arc, opposite) = longitude_arc(self, other)
  let lon = arc.abs()
  if self.lat == 0.0 && other.lat == 0.0 {
    return lon
  }
  if opposite == 0.0 {
    return match (self.lat_deg, other.lat_deg) {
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
