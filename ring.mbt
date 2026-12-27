///|
fn modulo(a : Int32, b : Int32) -> Int32 {
  let r = a % b
  if r < 0 {
    r + b
  } else {
    r
  }
}

///|
pub fn Grid::lonlat_to_ring(self : Grid, point : LonLat) -> Int32 {
  self.face_to_ring(self.point_face(point))
}

///|
// Called with a validated ring number or an integer face projection.
fn Grid::ring_layout(self : Grid, number : Int32) -> (Int32, Int32) {
  let n = self.nside
  if number < n {
    (2 * number * (number - 1), 4 * number)
  } else if number <= 3 * n {
    (2 * n * (n - 1) + (number - n) * 4 * n, 4 * n)
  } else {
    let r = 4 * n - number
    (self.npix - 2 * r * (r + 1), 4 * r)
  }
}

///|
/// A full latitude ring; start is its first RING pixel and count its length.
#derive(Eq, Debug)
pub struct RingInfo {
  number : Int32
  start : Int32
  count : Int32
  latitude : Double
  first_longitude : Double
}

///|
pub extend RingInfo with Eq::{equal, not_equal}

///|
pub extend RingInfo with @debug.Debug::{to_repr}

///|
pub fn Grid::ring_count(self : Grid) -> Int32 {
  4 * self.nside - 1
}

///|
// In the equatorial belt z=2*(2*n-r)/(3*n). Publish the exact
// degree knots instead of taking asin(1/2) and rounding a second time.
fn Grid::exact_ring_degrees(self : Grid, number : Int32) -> Double? {
  let phase = 4 * (2 * self.nside - number)
  if phase == 0 {
    Some(0.0)
  } else if phase.abs() == 3 * self.nside {
    Some(if phase > 0 { 30.0 } else { -30.0 })
  } else {
    None
  }
}

///|
pub fn Grid::ring_info(
  self : Grid,
  number : Int32,
) -> RingInfo raise HealpixError {
  let n = self.nside
  if number < 1 || number >= 4 * n {
    raise InvalidRange
  }
  let (start, count) = self.ring_layout(number)
  let first = if number >= n && number <= 3 * n && ((number + n) & 1) != 0 {
    0.0
  } else {
    deg_to_rad(180.0 / count.to_double())
  }
  let latitude = if number < n || number > 3 * n {
    polar_latitude((count / 4).to_double(), n.to_double(), number < n)
  } else if self.exact_ring_degrees(number) is Some(y) {
    deg_to_rad(y)
  } else {
    @math.asin((2 * n - number).to_double() * 2.0 / (3.0 * n.to_double()))
  }
  { number, start, count, latitude, first_longitude: first, }
}

///|
pub fn RingInfo::number(self : RingInfo) -> Int32 {
  self.number
}

///|
pub fn RingInfo::start(self : RingInfo) -> Int32 {
  self.start
}

///|
pub fn RingInfo::count(self : RingInfo) -> Int32 {
  self.count
}

///|
pub fn RingInfo::latitude(self : RingInfo) -> Double {
  self.latitude
}

///|
pub fn RingInfo::first_longitude(self : RingInfo) -> Double {
  self.first_longitude
}

///|
pub fn RingInfo::longitude_step(self : RingInfo) -> Double {
  2.0 * @math.PI / self.count.to_double()
}

///|
pub fn Grid::pixel_ring(
  self : Grid,
  pixel : Int32,
) -> RingInfo raise HealpixError {
  self.validate_pixel(pixel)
  let n = self.nside
  let cap = 2 * n * (n - 1)
  let number = if pixel < cap {
    (0.5 * (1.0 + (1.0 + 2.0 * pixel.to_double()).sqrt())).to_int()
  } else if pixel >= self.npix - cap {
    4 * n -
    (0.5 * (1.0 + (1.0 + 2.0 * (self.npix - 1 - pixel).to_double()).sqrt())).to_int()
  } else {
    n + (pixel - cap) / (4 * n)
  }
  self.ring_info(number)
}

///|
pub fn Grid::ring_center(
  self : Grid,
  pixel : Int32,
) -> LonLat raise HealpixError {
  let r = self.pixel_ring(pixel)
  let x = r.center_degrees(pixel - r.start)
  {
    lon: deg_to_rad(x),
    lat: r.latitude,
    phase_lon: deg_to_rad(x),
    lon_deg: Some(x),
    lat_deg: self.exact_ring_degrees(r.number),
    // Use the same half-step denominator as knot_point after reloading
    // this center. Ring populations scale exactly with nside, including
    // in the caps. Otherwise a third meridian can match only one of two
    // equal centers and take a different path through longitude_arc.
    ring_count: r.count * (8192 / self.nside),
  }
}

///|
// Use exactly the same rounding for the published center and the
// interpolation knot. An ulp here can mix in a bright adjacent pixel.
fn RingInfo::center_longitude(self : RingInfo, position : Int32) -> Double {
  deg_to_rad(self.center_degrees(position))
}

///|
fn RingInfo::center_degrees(self : RingInfo, position : Int32) -> Double {
  let phase = 2 * position + (if self.first_longitude == 0.0 { 0 } else { 1 })
  phase.to_double() * 180.0 / self.count.to_double()
}
