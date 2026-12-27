///|
// A center at subdivision s has offset (2*i + 1)/(2*s). Count half-steps
// on the finest supported grid, then cancel powers of two to recover (s, i).
// Scaling by a power of two is exact; adding the pixel origin first could
// round a neighbouring offset onto a center.
fn dyadic_center_axis(offset : Double, half_steps : Int32) -> (Int32, Int32)? {
  let x = offset * half_steps.to_double()
  let k = x.to_int()
  if k == 0 || k == half_steps || x != k.to_double() {
    return None
  }
  let shift = k.ctz() + 1
  Some((half_steps >> shift, k >> shift))
}

///|
/// Position within one NESTED pixel; (0,0) and (1,1) are opposite corners.
/// Coordinates describe the HEALPix curved face projection, not flat edges.
pub fn Grid::pixel_position(
  self : Grid,
  pixel : Int32,
  dx : Double,
  dy : Double,
) -> LonLat raise HealpixError {
  if !finite(dx) || !finite(dy) || dx < 0.0 || dx > 1.0 || dy < 0.0 || dy > 1.0 {
    raise InvalidAngle
  }
  if dx == 0.5 && dy == 0.5 {
    return self.nested_center(pixel)
  }
  let c = self.pixel_face(pixel)
  // A shared vertex may itself be the center of a coarser pixel.
  // On both integral face axes its index must be an odd multiple of
  // the same half-width. A face seam (0 or nside) is never a center.
  if (dx == 0.0 || dx == 1.0) && (dy == 0.0 || dy == 1.0) {
    let x = c.x + dx.to_int()
    let y = c.y + dy.to_int()
    let shift = x.ctz() + 1
    if shift <= self.level && shift == y.ctz() + 1 {
      let coarse = Grid::from_level(self.level - shift)
      let parent : FaceXY = { face: c.face, x: x >> shift, y: y >> shift, }
      return coarse.ring_center(coarse.face_to_ring(parent))
    }
  }
  let half_steps = 2 * (8192 / self.nside)
  if dyadic_center_axis(dx, half_steps) is Some((sx, x)) &&
    dyadic_center_axis(dy, half_steps) is Some((sy, y)) &&
    sx == sy {
    let fine = Grid::new(self.nside * sx)
    let child : FaceXY = { face: c.face, x: c.x * sx + x, y: c.y * sy + y, }
    return fine.ring_center(fine.face_to_ring(child))
  }
  face_lonlat(self, c.face, c.x.to_double(), c.y.to_double(), dx~, dy~)
}

///|
/// Samples the four curved edges, counterclockwise in face coordinates.
/// Returns 4*steps points, each corner once; the caller may close the polyline.
/// This is geometry for display, not an exact spherical polygon intersection.
pub fn Cell::boundary(
  self : Cell,
  steps : Int32,
  max_points : Int32,
) -> Array[LonLat] raise HealpixError {
  if steps < 1 || steps > 4096 {
    raise InvalidRange
  }
  if max_points < 0 || steps > max_points / 4 {
    raise ResourceLimit
  }
  let out : Array[LonLat] = []
  let n = steps.to_double()
  for edge = 0; edge < 4; edge = edge + 1 {
    for k = 0; k < steps; k = k + 1 {
      let t = k.to_double() / n
      let (x, y) = match edge {
        0 => (t, 0.0)
        1 => (1.0, t)
        2 => (1.0 - t, 1.0)
        _ => (0.0, 1.0 - t)
      }
      out.push(self.grid.pixel_position(self.pixel, x, y))
    }
  }
  out
}
