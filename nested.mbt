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
// Decide edge ownership once for both orderings. Keep longitude local to
// its quadrant so adding a large phase cannot erase a small edge offset.
fn Grid::point_face(self : Grid, point : LonLat) -> FaceXY {
  let z = @math.sin(point.lat)
  let za = z.abs()
  let tt = point.lon * (2.0 / @math.PI)
  let sector = @math.floor(tt).to_int().min(3)
  let tp = tt - sector.to_double()
  let n = self.nside
  if za <= 2.0 / 3.0 {
    // The two projected edges differ by at most n. Subtract the
    // distance to the polar transition before adding the integer offset:
    // floor(x + n) in floating point can round a west neighbour east.
    let x = n.to_double() * tp
    let d = n.to_double() * (0.5 - 0.75 * za)
    let lo = projection_floor(x, d)
    let hi = n + projection_floor(x, -d)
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
    let tmp = n.to_double() * (3.0 * (1.0 - za)).sqrt()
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
fn face_lonlat(grid : Grid, face : Int32, x : Double, y : Double) -> LonLat {
  let n = grid.nside.to_double()
  let jr = face_row(face).to_double() * n - x - y
  let (nr, z) = if jr < n {
    (jr, 1.0 - jr * jr / (3.0 * n * n))
  } else if jr > 3.0 * n {
    let r = 4.0 * n - jr
    (r, -1.0 + r * r / (3.0 * n * n))
  } else {
    (n, (2.0 * n - jr) * (2.0 / (3.0 * n)))
  }
  let lon = if nr <= 0.0 {
    face_phase(face).to_double() * @math.PI / 4.0
  } else {
    (face_phase(face).to_double() * nr + x - y) * @math.PI / (4.0 * nr)
  }
  { lon: wrap_longitude(lon), lat: @math.asin(clamp(z, -1.0, 1.0)), }
}

///|
pub fn Grid::nested_center(
  self : Grid,
  pixel : Int32,
) -> LonLat raise HealpixError {
  self.ring_center(self.nested_to_ring(pixel))
}
