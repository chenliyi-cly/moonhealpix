///|
/// Radians; longitude is canonicalized to [0, 2*pi), latitude to [-pi/2, pi/2].
#derive(Eq, Debug)
pub struct LonLat {
  lon : Double
  lat : Double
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
  let r = value % period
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
  { lon: wrap_longitude(lon), lat, }
}

///|
pub fn LonLat::degrees(lon : Double, lat : Double) -> LonLat raise HealpixError {
  if !finite(lon) || !finite(lat) || lat.abs() > 90.0 {
    raise InvalidAngle
  }
  LonLat::new(deg_to_rad(wrap_angle(lon, 360.0)), deg_to_rad(lat))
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
  self.lon * 180.0 / @math.PI
}

///|
pub fn LonLat::latitude_degrees(self : LonLat) -> Double {
  self.lat * 180.0 / @math.PI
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
    x: c * @math.cos(self.lon),
    y: c * @math.sin(self.lon),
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
  {
    lon: wrap_longitude(@math.atan2(self.y, self.x)),
    lat: @math.atan2(self.z, @math.hypot(self.x, self.y)),
  }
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
// Signed shortest arc. For a wrapped pair add the two positive distances
// to the seam. Recognize a half-turn computed in the input coordinate,
// even when subtracting the two rounded longitudes would lose one ulp.
fn longitude_delta(a : Double, b : Double) -> Double {
  let lo = a.min(b)
  let hi = a.max(b)
  let delta = if hi == lo + @math.PI {
    @math.PI
  } else if hi - lo > @math.PI {
    -(2.0 * @math.PI - hi + lo)
  } else {
    hi - lo
  }
  if a <= b {
    delta
  } else {
    -delta
  }
}

///|
pub fn LonLat::separation(self : LonLat, other : LonLat) -> Double {
  // A pole has no preferred longitude. Keep limiting rings and meridians
  // exact rather than recomputing their distances via three trig products.
  let half_pi = @math.PI / 2.0
  let lat = (self.lat - other.lat).abs()
  if self.lat.abs() == half_pi ||
    other.lat.abs() == half_pi ||
    self.lon == other.lon {
    return lat
  }
  let lon = longitude_delta(self.lon, other.lon).abs()
  if self.lat == 0.0 && other.lat == 0.0 {
    return lon
  }
  if lon == @math.PI {
    return @math.PI - (self.lat + other.lat).abs()
  }
  if lon == half_pi && (self.lat == 0.0 || other.lat == 0.0) {
    return half_pi
  }
  // Compute both half-chords directly. Neither a tiny distance nor its
  // antipodal complement is obtained by subtracting two near-unit vectors.
  let scale = @math.cos(self.lat).sqrt() * @math.cos(other.lat).sqrt()
  if lat < 1.0e-8 && lon < 1.0e-8 {
    // At this scale the omitted cubic term is below binary64 roundoff;
    // do not halve subnormal offsets before taking the norm.
    return @math.hypot(lat, scale * lon)
  }
  let near = @math.hypot(@math.sin(lat / 2.0), scale * @math.sin(lon / 2.0))
  let far = @math.hypot(
    @math.sin((self.lat + other.lat) / 2.0),
    scale * @math.cos(lon / 2.0),
  )
  2.0 * @math.atan2(near, far)
}
