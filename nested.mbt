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
  // Compare to the signed meridian before adding a turn. For example,
  // -22.5 and its immediate western neighbour both round to 337.5.
  let (lon, quadrant) = match point.lon_deg {
    Some(x) => (x % 360.0, 90.0)
    None => (point.phase_lon, @math.PI / 2.0)
  }
  let offset = if lon < 0.0 { 4.0 } else { 0.0 }
  let raw = lon / quadrant
  let phase = offset + raw
  let steps = 2.0 * 8192.0
  let signed = @math.round(raw * steps) / steps
  let nearest = offset + signed
  let edge = signed * quadrant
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
// Only a candidate close to an integer projection needs the low word.
// The trigger is not a tolerance for accepting a pixel: the sign of the
// recomputed residual, including in the polar cap, decides ownership.
priv struct EdgeValue {
  hi : Double
  lo : Double
}

///|
fn edge_sum(a : Double, b : Double) -> EdgeValue {
  let s = a + b
  let v = s - a
  { hi: s, lo: a - (s - v) + (b - v), }
}

///|
fn EdgeValue::add(self : EdgeValue, other : EdgeValue) -> EdgeValue {
  let v = edge_sum(self.hi, other.hi)
  edge_sum(v.hi, v.lo + (self.lo + other.lo))
}

///|
fn EdgeValue::neg(self : EdgeValue) -> EdgeValue {
  { hi: -self.hi, lo: -self.lo, }
}

///|
// Split each significand at 27 bits so the high product is exact. All
// operands here are bounded local angles, grid sizes or series terms.
fn EdgeValue::times(self : EdgeValue, other : EdgeValue) -> EdgeValue {
  let a = self.hi
  let b = other.hi
  let sa = 134217729.0 * a
  let sb = 134217729.0 * b
  let ah = sa - (sa - a)
  let bh = sb - (sb - b)
  let al = a - ah
  let bl = b - bh
  let p = a * b
  let residue = ah * bh - p + ah * bl + al * bh + al * bl
  edge_sum(p, residue + (self.lo * b + self.hi * other.lo))
}

///|
fn edge_value(x : Double) -> EdgeValue {
  { hi: x, lo: 0.0, }
}

///|
fn EdgeValue::divide(self : EdgeValue, d : Double) -> EdgeValue {
  let q = self.hi / d
  let p = edge_value(q).times(edge_value(d))
  edge_sum(q, (self.hi - p.hi + (self.lo - p.lo)) / d)
}

///|
// In the belt x <= asin(2/3); in the cap use half the colatitude.
// The omitted term is at most 0.74^29/29! < 2e-35.
fn EdgeValue::sine(self : EdgeValue) -> EdgeValue {
  let square = self.times(self).neg()
  let mut factor = edge_value(1.0)
  for k = 26; k >= 2; k = k - 2 {
    factor = edge_value(1.0).add(
      square.times(factor).divide((k * (k + 1)).to_double()),
    )
  }
  self.times(factor)
}

///|
fn EdgeValue::floor_index(self : EdgeValue) -> Int32 {
  let line = @math.floor(self.hi)
  if self.hi == line && self.lo < 0.0 {
    line.to_int() - 1
  } else {
    line.to_int()
  }
}

///|
fn near_grid_line(x : Double, n : Double) -> Bool {
  (x - @math.round(x)).abs() <= 8.0e-15 * n
}

///|
fn edge_radians() -> EdgeValue {
  { hi: @math.PI / 180.0, lo: 2.9486522708701687e-19, }
}

///|
fn edge_indices(
  point : LonLat,
  sector : Int32,
  tp : Double,
  n : Double,
) -> (Bool, Int32, Int32) {
  // A full turn can lose precision for signed angles in (-pi, 0).
  // Selectively converting them to the coarser positive branch can
  // reverse the order across an oblique edge. Keep grid knots exact.
  let phase = point.phase_lon
  let point = if (phase >= 0.0 || phase <= -@math.PI) &&
    phase != grid_meridian(phase) {
    partition_meridian(point)
  } else {
    point
  }
  let radians = edge_radians()
  let half_pi : EdgeValue = { hi: @math.PI / 2.0, lo: 6.123233995736766e-17, }
  let a = match point.lat_deg {
    Some(y) => edge_value(y.abs()).times(radians)
    None => {
      // A center often becomes a vertex on a finer grid. Its published
      // degree latitude and its raw radian must use the same low word of
      // the projection. Accept only the exact ring, never an adjacent ULP.
      let r = nearest_ring(point.lat)
      let y = point.lat.abs()
      if r > 0 && (try! (try! Grid::new(8192)).ring_info(r)).latitude == y {
        edge_value(point.latitude_degrees().abs()).times(radians)
        // Match the sole degree inverse accepted by mixed_latitude. A
        // rounded degree neighbour may have the very same public radian.
      } else if reversible_latitude(y) is Some(d) {
        edge_value(d).times(radians)
      } else {
        edge_value(y)
      }
    }
  }
  let t = match point.lon_deg {
    Some(x) => {
      let lon = x % 360.0
      let origin = if lon < 0.0 { sector - 4 } else { sector }
      edge_sum(lon, -origin.to_double() * 90.0).divide(90.0)
    }
    None => {
      // Published grid meridians have exact dyadic phases. Else restore
      // the division residual before subtracting the quadrant.
      let origin = if point.phase_lon < 0.0 { sector - 4 } else { sector }
      let phase = tp + origin.to_double()
      if phase * 16384.0 == @math.round(phase * 16384.0) &&
        point.phase_lon == phase * half_pi.hi {
        edge_value(tp)
      } else {
        let rem = edge_value(point.phase_lon).add(
          half_pi.times(edge_value(phase)).neg(),
        )
        edge_value(tp).add(rem.divide(half_pi.hi))
      }
    }
  }
  let size = edge_value(n)
  if a.hi <= 0.73 {
    let z = a.sine()
    let diff = z.times(edge_value(3.0)).add(edge_value(-2.0))
    if diff.hi <= 0.0 {
      let base = t.add(edge_value(0.5))
      let shift = z.times(edge_value(0.75))
      return (
        true,
        base.add(shift.neg()).times(size).floor_index(),
        base.add(shift).times(size).floor_index(),
      )
    }
  }
  let colat = half_pi.add(a.neg()).divide(2.0)
  let root6 : EdgeValue = { hi: 2.449489742783178, lo: 2.1686165181032462e-16, }
  let r = colat.sine().times(root6).times(size)
  let limit = n.to_int() - 1
  (
    false,
    r.times(t).floor_index().max(0).min(limit),
    r.times(edge_value(1.0).add(t.neg())).floor_index().max(0).min(limit),
  )
}

///|
// Decide edge ownership once for both orderings. Keep longitude local to
// its quadrant so adding a large phase cannot erase a small edge offset.
fn Grid::point_face(self : Grid, point : LonLat) -> FaceXY {
  // A latitude whose sine is exactly 1/2 places the projected point
  // on an integer vertex. sin(round(pi/6)) can land one ulp below it.
  let (latitude, knot) = match point.lat_deg {
    Some(y) => (y.abs(), 30.0)
    None => (point.lat.abs(), deg_to_rad(30.0))
  }
  let sine = @math.sin(point.lat.abs())
  // Preserve the strict side even when sin rounds a neighbour to 1/2.
  // The next representable sine on that side keeps floor monotone.
  let za = if latitude == knot {
    0.5
  } else if sine == 0.5 {
    let side = if latitude < knot { -1L } else { 1L }
    (0.5.reinterpret_as_int64() + side).reinterpret_as_double()
  } else {
    sine
  }
  let tt = grid_phase(point)
  let sector = @math.floor(tt).to_int().min(3)
  let tp = tt - sector.to_double()
  let n = self.nside
  let size = n.to_double()
  let (belt, lo, hi) = if za <= 2.0 / 3.0 {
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
    let y = size * (0.75 * za)
    let middle = x + size / 2.0
    if latitude != knot &&
      latitude != 0.0 &&
      (
        near_grid_line(middle - y, size) ||
        near_grid_line(middle + y, size) ||
        (za - 2.0 / 3.0).abs() < 2.0e-15
      ) {
      edge_indices(point, sector, tp, size)
    } else {
      (true, lo, hi)
    }
  } else {
    let tmp = if point.lat.abs() == @math.PI / 2.0 {
      0.0
    } else {
      n.to_double() * @math.cos(point.lat) * (3.0 / (1.0 + za)).sqrt()
    }
    let a = tp * tmp
    let b = (1.0 - tp) * tmp
    if tmp > 0.0 &&
      (
        (a > 0.5 && near_grid_line(a, size)) ||
        (b > 0.5 && near_grid_line(b, size)) ||
        (za - 2.0 / 3.0).abs() < 2.0e-15
      ) {
      edge_indices(point, sector, tp, size)
    } else {
      (
        false,
        @math.floor(a).to_int().min(n - 1),
        @math.floor(b).to_int().min(n - 1),
      )
    }
  }
  if belt {
    let (jp, jm) = if point.lat < 0.0 { (hi, lo) } else { (lo, hi) }
    let face = if jp / n == jm / n {
      4 + (sector + jp / n) % 4
    } else if jp < jm {
      sector
    } else {
      sector + 8
    }
    { face, x: jm % n, y: n - jp % n - 1, }
  } else {
    let (jp, jm) = (lo, hi)
    if point.lat >= 0.0 {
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
