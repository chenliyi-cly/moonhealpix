///|
#derive(Eq, Debug)
pub(all) enum Ordering {
  Ring
  Nested
}

///|
pub extend Ordering with Eq::{equal, not_equal}

///|
pub extend Ordering with @debug.Debug::{to_repr}

///|
pub fn Grid::nested_to_ring(
  self : Grid,
  pixel : Int32,
) -> Int32 raise HealpixError {
  self.face_to_ring(self.pixel_face(pixel))
}

///|
fn Grid::face_to_ring(self : Grid, c : FaceXY) -> Int32 {
  // Integer half-steps avoid rounding the longitude a second time on
  // polar edges, where floor(longitude * ring) may select the next cell.
  let number = face_row(c.face) * self.nside - c.x - c.y - 1
  let (start, count) = self.ring_layout(number)
  let phase = face_phase(c.face) * (count / 4) + c.x - c.y
  start + modulo(phase, 2 * count) / 2
}

///|
pub fn Grid::ring_to_nested(
  self : Grid,
  pixel : Int32,
) -> Int32 raise HealpixError {
  self.lonlat_to_nested(self.ring_center(pixel))
}

///|
pub fn Grid::convert(
  self : Grid,
  pixel : Int32,
  from : Ordering,
  to : Ordering,
) -> Int32 raise HealpixError {
  self.validate_pixel(pixel)
  match (from, to) {
    (Nested, Ring) => self.nested_to_ring(pixel)
    (Ring, Nested) => self.ring_to_nested(pixel)
    _ => pixel
  }
}

///|
pub fn Grid::index(
  self : Grid,
  point : LonLat,
  ordering : Ordering,
) -> Int32 raise HealpixError {
  match ordering {
    Ring => self.lonlat_to_ring(point)
    Nested => self.lonlat_to_nested(point)
  }
}

///|
pub fn Grid::center(
  self : Grid,
  pixel : Int32,
  ordering : Ordering,
) -> LonLat raise HealpixError {
  match ordering {
    Ring => self.ring_center(pixel)
    Nested => self.nested_center(pixel)
  }
}
