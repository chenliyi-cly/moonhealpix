///|
/// A closed convex minor-arc polygon contained in an open hemisphere.
/// Vertex winding may be either direction. Non-convex, duplicate and antipodal
/// edges are rejected instead of silently reinterpreted as a different region.
struct SphericalPolygon {
  vertices : Array[LonLat]
  normals : Array[Vector]
}

///|
// Express the cross product in a frame whose meridian bisects the
// longitude arc. Reversing an edge uses the same frame and negates the
// normal. Longitude alone cannot distinguish a short edge from a nearly
// antipodal one: even points on opposite polar caps may share a meridian.
fn edge_normal(a : LonLat, b : LonLat) -> Vector raise HealpixError {
  let half_pi = @math.PI / 2.0
  if a.lat.abs() == half_pi || b.lat.abs() == half_pi {
    let (lat, lon) = if a.lat.abs() == half_pi {
      (a.lat, b.lon)
    } else {
      (-b.lat, a.lon)
    }
    let sign = if lat > 0.0 { 1.0 } else { -1.0 }
    return Vector::new(-sign * @math.sin(lon), sign * @math.cos(lon), 0.0)
  }
  let (d, opposite) = longitude_arc(a, b)
  let mid = a.lon.min(b.lon) + (if a.lon <= b.lon { d } else { -d }) / 2.0
  let (sh, ch) = if d.abs() <= half_pi {
    (@math.sin(d / 2.0), @math.cos(d / 2.0))
  } else {
    let residual = opposite / 2.0
    let sign = if d < 0.0 { -1.0 } else { 1.0 }
    (sign * @math.cos(residual), @math.sin(residual))
  }
  // Use the small latitude sum/difference directly. For the other one,
  // add like-signed products instead of rounding a value close to ±pi.
  let ca = latitude_cos(a)
  let cb = latitude_cos(b)
  let sa = @math.sin(a.lat)
  let sb = @math.sin(b.lat)
  let (sum_sin, diff_sin) = if (a.lat < 0.0) == (b.lat < 0.0) {
    (sa * cb + ca * sb, @math.sin(latitude_offset(a, b, false)))
  } else {
    (@math.sin(latitude_offset(a, b, true)), sa * cb - ca * sb)
  }
  let x = -sh * sum_sin
  let y = ch * diff_sin
  let co = @math.cos(mid)
  let si = @math.sin(mid)
  Vector::new(x * co - y * si, x * si + y * co, 2.0 * sh * ch * (ca * cb))
}

///|
pub fn SphericalPolygon::new(
  vertices : Array[LonLat],
  max_vertices : Int32,
) -> SphericalPolygon raise HealpixError {
  if max_vertices < 0 || vertices.length() > max_vertices {
    raise ResourceLimit
  }
  if vertices.length() < 3 || vertices.length() > 4096 {
    raise InvalidData
  }
  let vs = vertices.map(p => p.vector())
  let mut sx = 0.0
  let mut sy = 0.0
  let mut sz = 0.0
  for v in vs {
    sx = sx + v.x
    sy = sy + v.y
    sz = sz + v.z
  }
  let middle = Vector::new(sx, sy, sz)
  // Non-adjacent repeats also encode a duplicate winding. Antipodal pairs
  // cannot lie in an open hemisphere, irrespective of their edge positions.
  for i = 0; i < vs.length(); i = i + 1 {
    for j = i + 1; j < vs.length(); j = j + 1 {
      let d = vs[i].separation(vs[j])
      if d < 1.0e-12 || d > @math.PI - 1.0e-12 {
        raise InvalidData
      }
    }
  }
  let normals : Array[Vector] = []
  let mut winding = 0
  for i = 0; i < vs.length(); i = i + 1 {
    let a = vs[i]
    let b = vs[(i + 1) % vs.length()]
    let length = a.separation(b)
    if length < 1.0e-12 || length > @math.PI - 1.0e-12 {
      raise InvalidData
    }
    let n = edge_normal(vertices[i], vertices[(i + 1) % vs.length()])
    let side = n.dot(middle)
    if side.abs() <= 1.0e-14 {
      raise InvalidData
    }
    let sign = if side > 0.0 { 1 } else { -1 }
    if winding != 0 && sign != winding {
      raise InvalidData
    }
    winding = sign
    let inward = if sign > 0 { n } else { { x: -n.x, y: -n.y, z: -n.z, } }
    for v in vs {
      if inward.dot(v) < -1.0e-14 {
        raise InvalidData
      }
    }
    normals.push(inward)
  }
  // The vertex average is an interior direction, but need not be a
  // hemisphere pole (e.g. a long, thin triangle). Inward edge normals have
  // nonnegative dot products with every vertex. Their sum gives a strict
  // separating hemisphere for the nondegenerate convex polygon.
  let mut nx = 0.0
  let mut ny = 0.0
  let mut nz = 0.0
  for n in normals {
    nx = nx + n.x
    ny = ny + n.y
    nz = nz + n.z
  }
  let pole = Vector::new(nx, ny, nz)
  for v in vs {
    if pole.dot(v) <= 1.0e-14 {
      raise InvalidData
    }
  }
  { vertices: vertices.copy(), normals, }
}

///|
pub fn SphericalPolygon::vertices(self : SphericalPolygon) -> Array[LonLat] {
  self.vertices.copy()
}

///|
/// Closed halfspaces, with 1e-14 unit-vector roundoff allowance at edges.
pub fn SphericalPolygon::contains(
  self : SphericalPolygon,
  point : LonLat,
) -> Bool {
  let v = point.vector()
  self.normals.all(n => n.dot(v) >= -1.0e-14)
}

///|
/// Center queries use exact great-circle halfspaces, not a flat lon/lat box.
/// Returns NESTED intervals; max_work includes each visited hierarchy node.
pub fn Grid::query_polygon(
  self : Grid,
  polygon : SphericalPolygon,
  max_pixels : Int32,
  max_work : Int32,
) -> PixelSet raise HealpixError {
  region_centers(self, PolygonRegion(polygon), max_pixels, max_work).pixels
}
