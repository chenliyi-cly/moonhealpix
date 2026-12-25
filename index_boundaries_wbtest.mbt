///|
test "one ulp west of the transition vertex stays on the correct ring" {
  let g = Grid::new(2)
  // At |sin(lat)| = 2/3 the rings start at 4 and 36. Their eight
  // centres are spaced by 45 degrees, with the first at 22.5 degrees.
  let lon = 2.3561944901923444
  for (lat, expected) in [(0.7297276562269663, 6), (-0.7297276562269663, 38)] {
    let p = LonLat::new(lon, lat)
    assert_eq(g.lonlat_to_ring(p), expected)
    assert_eq(g.nested_to_ring(g.lonlat_to_nested(p)), expected)
  }
  let p = LonLat::new(5.497787143782137, -0.7297276562269663)
  assert_eq(g.index(p, Ring), 42)
}

///|
test "pixel corners and their adjacent representable longitudes agree in both orderings" {
  for level = 0; level <= 13; level = level + 1 {
    let g = Grid::from_level(level)
    let last = g.nside() - 1
    for face = 0; face < 12; face = face + 1 {
      for x in [0, last / 2, last] {
        for y in [0, last / 2, last] {
          let i = g.face_pixel(FaceXY::new(g, face, x, y))
          for (dx, dy) in [(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)] {
            let p = g.pixel_position(i, dx, dy)
            let bits = p.longitude().reinterpret_as_int64()
            for b in [bits, (bits - 1L).max(0L), bits + 1L] {
              let q = LonLat::new(b.reinterpret_as_double(), p.latitude())
              let ring = g.index(q, Ring)
              g.validate_pixel(ring)
              let nested = g.index(q, Nested)
              assert_eq(g.nested_to_ring(nested), ring)
              assert_eq(g.ring_to_nested(ring), nested)
            }
          }
        }
      }
    }
  }
}

///|
test "a RING map sample does not change after reordering at a polar vertex" {
  let g = Grid::new(4)
  let size = g.npix()
  let m = ScalarMap::new(
    g,
    Ring,
    Array::makei(size, i => Some(i.to_double())),
    size,
  )
  let p = LonLat::new(2.617993877991494, 0.948427838239876)
  assert_eq(m.sample(p), m.reorder(Nested).sample(p))
}

///|
test "equatorial sector boundaries preserve the immediate western neighbour" {
  let g = Grid::new(1)
  for j = 0; j < 4; j = j + 1 {
    let middle = (2 * j + 1).to_double() * @math.PI / 4.0
    let bits = middle.reinterpret_as_int64()
    for delta in [-1L, 0L, 1L] {
      let p = LonLat::new((bits + delta).reinterpret_as_double(), 0.0)
      let expected = if delta < 0L { 4 + j } else { 4 + (j + 1) % 4 }
      assert_eq(g.lonlat_to_ring(p), expected)
      assert_eq(g.lonlat_to_nested(p), expected)
    }
  }
}

///|
test "all equatorial meridians keep their immediate western and eastern neighbours" {
  for level = 1; level <= 13; level = level + 1 {
    let g = Grid::from_level(level)
    let n = g.nside()
    let start = 6 * n * n - 2 * n
    for k = 1; k < 4 * n; k = k + 1 {
      let lon = k.to_double() * @math.PI / (2 * n).to_double()
      for delta in [-1L, 0L, 1L] {
        let p = LonLat::new(
          (lon.reinterpret_as_int64() + delta).reinterpret_as_double(),
          0.0,
        )
        let expected = start + k - (if delta < 0L { 1 } else { 0 })
        assert_eq(g.lonlat_to_ring(p), expected)
        assert_eq(g.nested_to_ring(g.lonlat_to_nested(p)), expected)
      }
    }
  }
}

///|
test "a latitude just north or south of an equatorial vertex selects its adjacent ring" {
  for level = 0; level <= 13; level = level + 1 {
    let g = Grid::from_level(level)
    let n = g.nside()
    let start = 6 * n * n - 2 * n
    for k in [0, n, 3 * n, 4 * n - 1] {
      let lon = if n == 1 {
        (2 * k + 1).to_double() * @math.PI / 4.0
      } else {
        k.to_double() * @math.PI / (2 * n).to_double()
      }
      for sign in [-1, 1] {
        let p = LonLat::new(lon, sign.to_double() * 1.0e-18)
        let expected = start - sign * 4 * n + k
        assert_eq(g.lonlat_to_ring(p), expected)
        assert_eq(g.nested_to_ring(g.lonlat_to_nested(p)), expected)
      }
    }
  }
}
