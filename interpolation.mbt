// SPDX-License-Identifier: BSD-3-Clause
// Latitude-ring bilinear interpolation adapted from astropy-healpix 1.1.3,
// astropy_healpix/interpolation.c (Astropy Developers, 2016-2018), and
// cextern/astrometry.net/healpix.c (Astrometry.net Developers, 2006-2015).
// Original notices and conditions are retained in LICENSES; see THIRD_PARTY.md.
// Source SHA-256: 54150c2a32a95083a3aa4aa3578813f95892ef7b1c825a810a9a21096396da06.

///|
/// Astrometry.net's face projection chooses the interpolation anchor. The
/// existing index API has a different ownership convention at exact edges;
/// this local version also avoids 1-sin(lat) cancellation near a polar ring.
/// This matters even for zero-weight corners under strict missing propagation.
fn interpolation_anchor(
  grid : Grid,
  point : LonLat,
) -> Int32 raise HealpixError {
  let z = @math.sin(point.lat)
  let cosine = @math.cos(point.lat)
  let phi = wrap_longitude(
    @math.atan2(cosine * @math.sin(point.lon), cosine * @math.cos(point.lon)),
  )
  let half_pi = @math.PI / 2.0
  let phase = phi % half_pi
  let sector = @math.round((phi - phase) / half_pi).to_int() % 4
  let n = grid.nside.to_double()
  let (face, xx, yy) = if z.abs() >= 2.0 / 3.0 {
    let scale = cosine / (1.0 + z.abs()).sqrt() * 3.0.sqrt()
    let kx = scale * (n * (2.0 * phase - @math.PI) / @math.PI).abs()
    let ky = scale * n * 2.0 * phase / @math.PI
    if z >= 0.0 {
      (sector, n - kx, n - ky)
    } else {
      (8 + sector, ky, kx)
    }
  } else {
    let zunits = (z + 2.0 / 3.0) / (4.0 / 3.0)
    let phiunits = phase / half_pi
    let x = (zunits + phiunits) * n
    let y = (zunits - phiunits + 1.0) * n
    if x >= n {
      if y >= n {
        (sector, x - n, y - n)
      } else {
        (4 + (sector + 1) % 4, x - n, y)
      }
    } else if y >= n {
      (sector + 4, x, y - n)
    } else {
      (sector + 8, x, y)
    }
  }
  let x = @math.floor(xx).to_int().max(0).min(grid.nside - 1)
  let y = @math.floor(yy).to_int().max(0).min(grid.nside - 1)
  grid.nested_to_ring(grid.face_pixel(FaceXY::new(grid, face, x, y)))
}

///|
// Compare in the input unit: adjacent degree values can round to identical
// radians. In the equatorial belt sin(lat) = 2(2n - r)/(3n), so the knots
// with sine +/-1/2 are exactly +/-30 degrees, not a rounded asin round trip.
fn interpolation_latitude_delta(
  grid : Grid,
  point : LonLat,
  ring : RingInfo,
) -> Double {
  match point.lat_deg {
    None => point.lat - ring.latitude
    Some(lat) => {
      let degrees = grid
        .exact_ring_degrees(ring.number)
        .unwrap_or(ring.latitude * 180.0 / @math.PI)
      lat - degrees
    }
  }
}

///|
fn interpolation_longitude_delta(
  point : LonLat,
  ring : RingInfo,
  position : Int32,
) -> Double {
  let (x, period) = match point.lon_deg {
    None => (point.phase_lon, 2.0 * @math.PI)
    Some(lon) => (lon % 360.0, 360.0)
  }
  fn knot(i : Int32) -> Double {
    match point.lon_deg {
      Some(_) => ring.center_degrees(i)
      None => ring.center_longitude(i)
    }
  }
  // Shift the integer phase, not the rounded longitude. A western knot
  // just below a full turn then has the same precision as its eastern twin.
  let center = knot(position)
  let delta = if x - center < -period / 2.0 {
    x - knot(position - ring.count)
  } else {
    x - center
  }
  if delta > period / 2.0 {
    x - period - center
  } else if delta < -period / 2.0 {
    // A negative degree remainder can itself be nearly a full turn west.
    x + period - knot(position - ring.count)
  } else {
    delta
  }
}

///|
fn interpolation_same_side(a : Double, b : Double) -> Bool {
  (a > 0.0 && b > 0.0) || (a < 0.0 && b < 0.0)
}

///|
// Each coefficient uses distances to the opposite endpoints, never
// 1 - (almost 1). Multiply by the smaller distance last: rounding a
// subnormal row weight before splitting it can erase both corners.
fn interpolation_weight(
  x : Double,
  width : Double,
  y : Double,
  height : Double,
) -> Double {
  if x == width {
    y / height
  } else if y == height {
    x / width
  } else if x < y {
    x * (y / height / width)
  } else {
    y * (x / width / height)
  }
}

///|
fn interpolation_ring_pair(
  ring : RingInfo,
  pixel : Int32,
  point : LonLat,
  y : Double,
  height : Double,
) -> (Int32, Int32, Double, Double) {
  let position = pixel - ring.start
  let a = interpolation_longitude_delta(point, ring, position)
  let direction = if a < 0.0 { -1 } else { 1 }
  let next = modulo(position + direction, ring.count)
  let b = interpolation_longitude_delta(point, ring, next)
  // A rounded projection at a vertex can start one pixel too far away.
  if interpolation_same_side(a, b) {
    return interpolation_ring_pair(ring, ring.start + next, point, y, height)
  }
  let width = a.abs() + b.abs()
  let w0 = interpolation_weight(b.abs(), width, y, height)
  let w1 = interpolation_weight(a.abs(), width, y, height)
  (pixel, ring.start + next, w0, w1)
}

///|
fn interpolation_ring_pixel(
  grid : Grid,
  ring : RingInfo,
  point : LonLat,
) -> Int32 {
  // Match astropy's choice of initial pixel on the second ring.
  let offset = if ring.count == 4 * grid.nside && (ring.number & 1) == 1 {
    0.5
  } else {
    0.0
  }
  let position = @math.floor(point.lon / ring.longitude_step() + offset)
    .to_int()
    .min(ring.count - 1)
  ring.start + position
}

///|
/// Four pixels and matching bilinear weights, in the requested ordering.
/// The first pair brackets longitude on the containing pixel's latitude
/// ring; the second pair is on the adjacent ring toward the query latitude.
/// At a pole the four pixels of the nearest ring have weight 1/4 each.
/// Between that ring and its pole, blend longitude interpolation with their
/// mean. Weights are nonnegative and sum to one (up to floating point error).
/// At exact pixel/ring boundaries a zero-weight slot may choose either side;
/// slot order is not a compass order. No dense map is allocated.
pub fn Grid::bilinear_interpolation_weights(
  self : Grid,
  point : LonLat,
  ordering : Ordering,
) -> (Array[Int32], Array[Double]) raise HealpixError {
  let mut anchor = interpolation_anchor(self, point)
  let mut ring = self.pixel_ring(anchor)
  let mut delta = interpolation_latitude_delta(self, point, ring)
  let step = if delta > 0.0 { -1 } else { 1 }
  let mut adjacent : (RingInfo, Double)? = None
  // Keep the projected anchor for ties, but never extrapolate from two
  // rings on the same side of the query. In particular a tiny latitude
  // can disappear in the projection's equatorial offset.
  while ring.number + step >= 1 && ring.number + step <= self.ring_count() {
    let other = self.ring_info(ring.number + step)
    let d = interpolation_latitude_delta(self, point, other)
    if !interpolation_same_side(delta, d) {
      adjacent = Some((other, d))
      break
    }
    ring = other
    delta = d
    anchor = interpolation_ring_pixel(self, ring, point)
  }
  let y0 = match adjacent {
    Some((_, d)) => d.abs()
    None =>
      match point.lat_deg {
        Some(lat) => 90.0 - lat.abs()
        None => @math.PI / 2.0 - point.lat.abs()
      }
  }
  let y1 = delta.abs()
  let height = y0 + y1
  let (first, second, w0, w1) = interpolation_ring_pair(
    ring, anchor, point, y0, height,
  )
  let (third, fourth, weights) = if adjacent is Some((other, _)) {
    let pixel = interpolation_ring_pixel(self, other, point)
    let (third, fourth, w2, w3) = interpolation_ring_pair(
      other, pixel, point, y1, height,
    )
    (third, fourth, [w0, w1, w2, w3])
  } else {
    let mean = 0.25 * (y1 / height)
    let third = ring.start + modulo(first - ring.start + 2, 4)
    let fourth = ring.start + modulo(second - ring.start + 2, 4)
    (third, fourth, [w0 + mean, w1 + mean, mean, mean])
  }
  let pixels = [first, second, third, fourth]
  if ordering == Nested {
    for i = 0; i < 4; i = i + 1 {
      pixels[i] = self.ring_to_nested(pixels[i])
    }
  }
  (pixels, weights)
}

///|
/// Bilinear sampling with strict missing-value propagation: if any of the
/// four returned stencil pixels is None (even at zero weight), return None.
/// This mirrors NaN propagation on the returned stencil without storing NaNs.
/// At exact boundaries, floating point tie choices can change zero-weight
/// corners relative to another implementation, and hence its missing result.
/// Values are not renormalized around missing pixels. Nonfinite arithmetic
/// raises InvalidData; the map and its ordering are never changed.
pub fn ScalarMap::interpolate_bilinear(
  self : ScalarMap,
  point : LonLat,
) -> Double? raise HealpixError {
  let (pixels, weights) = self.grid.bilinear_interpolation_weights(
    point,
    self.ordering,
  )
  // Check the whole stencil before arithmetic so missingness wins over an
  // overflow in an earlier partial sum.
  for pixel in pixels {
    if self.data[pixel] is None {
      return None
    }
  }
  // The order of the four slots changes with longitude even at a pole.
  // Accumulate the exact binary products, sharing the map statistics
  // primitives. Divide by the actual sum of the four rounded weights so
  // constant fields remain constant even at the limits of binary64.
  let mut vx = 971
  let mut wx = 971
  for i = 0; i < 4; i = i + 1 {
    if weights[i] > 0.0 {
      let x = self.data[pixels[i]].unwrap()
      if x != 0.0 {
        vx = vx.min(unit_exponent(x))
      }
      wx = wx.min(unit_exponent(weights[i]))
    }
  }
  let mut total = 0N
  let mut sum = 0N
  for i = 0; i < 4; i = i + 1 {
    if weights[i] > 0.0 {
      let wi = aligned_integer(weights[i], wx)
      total = total + wi
      sum = sum + wi * aligned_integer(self.data[pixels[i]].unwrap(), vx)
    }
  }
  if total.is_zero() {
    raise InvalidData
  }
  Some(rounded_ratio(sum, total, vx))
}
