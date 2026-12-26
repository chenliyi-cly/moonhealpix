///|
// Correct only when addition rounded a value just below a grid line up
// to that integer. An error-free TwoSum residual distinguishes this from
// a point exactly on the edge, without a tolerance that moves the edge.
fn projection_floor(x : Double, offset : Double) -> Int32 {
  let sum = x + offset
  let line = @math.floor(sum)
  if sum == line {
    let v = sum - x
    let residual = x - (sum - v) + (offset - v)
    if residual < 0.0 {
      return line.to_int() - 1
    }
  }
  line.to_int()
}

///|
// At a grid meridian multiplication by 2/pi can round adjacent radians
// to exactly the same phase. Compare in the input unit against the same
// half-steps used by face_lonlat. Use the finest grid for every level so
// a point keeps the same side when the resolution changes.
fn grid_phase(point : LonLat) -> Double {
  // Do not compare a degree input through a separately rounded radian
  // projection: at 247.5 degrees that moves even an exact vertex east.
  let (lon, quadrant) = match point.lon_deg {
    Some(x) => (canonical_degrees(x), 90.0)
    None => (point.lon, @math.PI / 2.0)
  }
  let phase = lon / quadrant
  let steps = 2.0 * 8192.0
  let nearest = @math.round(phase * steps) / steps
  let edge = nearest * quadrant
  if lon == edge {
    nearest
  } else if phase == nearest {
    let side = if lon < edge { -1L } else { 1L }
    (phase.reinterpret_as_int64() + side).reinterpret_as_double()
  } else {
    phase
  }
}

///|
// Decide edge ownership once for both orderings. Keep longitude local to
// its quadrant so adding a large phase cannot erase a small edge offset.
fn Grid::point_face(self : Grid, point : LonLat) -> FaceXY {
  // A latitude whose sine is exactly 1/2 places the projected point
  // on an integer vertex. sin(round(pi/6)) can land one ulp below it.
  let half_sine = match point.lat_deg {
    Some(y) => y.abs() == 30.0
    None => point.lat.abs() == deg_to_rad(30.0)
  }
  let z = if half_sine {
    if point.lat < 0.0 {
      -0.5
    } else {
      0.5
    }
  } else {
    @math.sin(point.lat)
  }
  let za = z.abs()
  let tt = grid_phase(point)
  let sector = @math.floor(tt).to_int().min(3)
  let tp = tt - sector.to_double()
  let n = self.nside
  if za <= 2.0 / 3.0 {
    // Measure from the nearer latitude anchor. Near the equator, rounding
    // 0.5 - 0.75*abs(z) first can erase the entire latitude displacement.
    // For n=1 the equatorial anchor is a half-step, not an integer.
    let x = n.to_double() * tp
    let (lo, hi) = if za < 1.0 / 3.0 && (n > 1 || tp >= 0.25) {
      let y = n.to_double() * (0.75 * za)
      let u = if n == 1 { x - 0.5 } else { x }
      let anchor = (n + 1) / 2
      (anchor + projection_floor(u, -y), anchor + projection_floor(u, y))
    } else {
      let d = n.to_double() * (0.5 - 0.75 * za)
      (projection_floor(x, d), n + projection_floor(x, -d))
    }
    let (jp, jm) = if z < 0.0 { (hi, lo) } else { (lo, hi) }
    let face = if jp / n == jm / n {
      4 + (sector + jp / n) % 4
    } else if jp < jm {
      sector
    } else {
      sector + 8
    }
    { face, x: jm % n, y: n - jp % n - 1, }
  } else {
    let tmp = if point.lat.abs() == @math.PI / 2.0 {
      0.0
    } else {
      n.to_double() * @math.cos(point.lat) * (3.0 / (1.0 + za)).sqrt()
    }
    let jp = @math.floor(tp * tmp).to_int().min(n - 1)
    let jm = @math.floor((1.0 - tp) * tmp).to_int().min(n - 1)
    if z >= 0.0 {
      { face: sector, x: n - jm - 1, y: n - jp - 1, }
    } else {
      { face: sector + 8, x: jp, y: jm, }
    }
  }
}

///|
/// HEALPix NESTED angular indexing. At shared edges the standard floor-based
/// ownership rule applies; longitude is in [0, 2*pi).
pub fn Grid::lonlat_to_nested(
  self : Grid,
  point : LonLat,
) -> Int32 raise HealpixError {
  self.face_pixel(self.point_face(point))
}

///|
pub fn Grid::vector_to_nested(
  self : Grid,
  vector : Vector,
) -> Int32 raise HealpixError {
  self.lonlat_to_nested(vector.lonlat())
}

///|
fn face_row(face : Int32) -> Int32 {
  2 + face / 4
}

///|
fn face_phase(face : Int32) -> Int32 {
  2 * (face % 4) + (if face / 4 == 1 { 0 } else { 1 })
}

///|
/// Continuous HEALPix face projection; coordinates run from 0 to nside.
fn face_lonlat(
  grid : Grid,
  face : Int32,
  x : Double,
  y : Double,
  dx~ : Double = 0.0,
  dy~ : Double = 0.0,
) -> LonLat {
  let n = grid.nside.to_double()
  // Subtract the integral pixel origin before applying the subpixel
  // offsets. In particular do not subtract a rounded ring from 4*n.
  let north = face < 4
  let u = if north { n - y - dy } else { x + dx }
  let v = if north { n - x - dx } else { y + dy }
  let r = u + v
  if (north || face >= 8) && r < n {
    let phase = if r == 0.0 { 0.5 } else { u / r }
    let sector = (face % 4).to_double()
    let lon = (sector + phase) * (@math.PI / 2.0)
    // Keep an interior point inside its sector when adding the sector
    // rounds the angle onto its eastern edge, including the 2*pi seam.
    let east = (sector + 1.0) * (@math.PI / 2.0)
    let inside = if v > 0.0 && lon >= east {
      (east.reinterpret_as_int64() - 1L).reinterpret_as_double()
    } else {
      wrap_longitude(lon)
    }
    return radians_point(inside, polar_latitude(r, n, north))
  }
  let height = (2 - face_row(face)).to_double() * n + x + y + (dx + dy)
  let phase = face_phase(face).to_double() * n + x - y + (dx - dy)
  let lon = phase * @math.PI / (4.0 * n)
  radians_point(wrap_longitude(lon), @math.asin(height * 2.0 / (3.0 * n)))
}

///|
pub fn Grid::nested_center(
  self : Grid,
  pixel : Int32,
) -> LonLat raise HealpixError {
  self.ring_center(self.nested_to_ring(pixel))
}
