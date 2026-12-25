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
  // A tiny negative remainder can round up to the period on addition.
  if y >= period || y == 0.0 {
    0.0
  } else {
    y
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
pub fn LonLat::separation(self : LonLat, other : LonLat) -> Double {
  self.vector().separation(other.vector())
}
