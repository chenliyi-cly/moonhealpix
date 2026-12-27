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

///|
test "subpixel offsets remain distinct from either pole at maximum resolution" {
  let g = Grid::new(8192)
  for (pixel, sign) in [(67108863, 1.0), (536870912, -1.0)] {
    let pole = LonLat::degrees(0.0, 90.0 * sign)
    for d in [5.0e-5, 1.0e-6, 1.0e-8] {
      let offset = if sign > 0.0 { 1.0 - d } else { d }
      let p = g.pixel_position(pixel, offset, offset)
      // Small-angle polar distance sqrt(2/3) * (2d/n); cubic term < 1e-24.
      let expected = 0.816496580927726 * (2.0 * d / 8192.0)
      assert_true((p.separation(pole) - expected).abs() < 4.0e-16)
      assert_eq(g.lonlat_to_nested(p), pixel)
      let catalog = Catalog::new(g, [p, pole], 2)
      assert_eq(catalog.query_cone(pole, 0.0, 2, 32).length(), 1)
    }
  }
}

///|
test "tiny negative longitudes stay west of the seam in points, boxes and catalogs" {
  let zero = LonLat::new(0.0, 0.0)
  assert_eq(LonLat::new(-2.0 * @math.PI, 0.0), zero)
  assert_eq(LonLat::degrees(-360.0, 0.0), zero)
  for
    (west, box) in [
      (
        LonLat::new(-1.0e-16, 0.0),
        LonLatBox::new(-1.0e-16, 1.0e-16, -1.56, 1.56),
      ),
      (
        LonLat::degrees(-1.0e-15, 0.0),
        LonLatBox::degrees(-1.0e-15, 1.0e-15, -89.0, 89.0),
      ),
    ] {
    assert_true(
      west.longitude() < 2.0 * @math.PI && west.longitude() > @math.PI,
    )
    assert_true(box.contains(west))
    assert_false(box.contains(zero))
    for level = 1; level <= 13; level = level + 1 {
      let g = Grid::from_level(level)
      let ring = g.ring_info(2 * g.nside())
      let last = ring.start() + ring.count() - 1
      assert_eq(g.lonlat_to_ring(west), last)
      assert_eq(g.lonlat_to_nested(west), g.ring_to_nested(last))
    }
    let g = Grid::new(2)
    assert_eq(g.query_box(box, 48, 200).count(), 0)
    assert_eq(
      Catalog::new(g, [west, zero], 2).query_cone(zero, 0.0, 2, 30).length(),
      1,
    )
  }
}

///|
test "one subpixel step inside a polar sector is not the next sector" {
  let d = 1.1102230246251565e-16
  for level = 0; level <= 13; level = level + 1 {
    let g = Grid::from_level(level)
    let area = g.nside() * g.nside()
    for k = 0; k < 4; k = k + 1 {
      let north = (k + 1) * area - 1
      let south = (k + 8) * area
      for (pixel, x, y) in [(north, 1.0 - d, 0.25), (south, 0.75, d)] {
        let point = g.pixel_position(pixel, x, y)
        assert_true(point.longitude() < (k + 1).to_double() * (@math.PI / 2.0))
        assert_true(point.longitude() > k.to_double() * (@math.PI / 2.0))
        assert_eq(g.lonlat_to_nested(point), pixel)
      }
      let edge = g.pixel_position(north, 1.0, 0.25)
      assert_eq(edge.longitude(), ((k + 1) % 4).to_double() * (@math.PI / 2.0))
    }
  }
}

///|
test "degree meridians keep adjacent bins on every quadrant and level" {
  for level in 1..<14 {
    let g = Grid::from_level(level)
    let n = g.nside()
    let start = 6 * n * n - 2 * n
    for k in 1..<(4 * n) {
      let lon = k.to_double() * 90.0 / n.to_double()
      let left = (lon.reinterpret_as_int64() - 1L).reinterpret_as_double()
      let right = (lon.reinterpret_as_int64() + 1L).reinterpret_as_double()
      assert_eq(g.lonlat_to_ring(LonLat::degrees(left, 0.0)), start + k - 1)
      assert_eq(g.lonlat_to_ring(LonLat::degrees(right, 0.0)), start + k)
      for sign in [-1, 1] {
        let p = LonLat::degrees(lon, sign.to_double() * 1.0e-14)
        let index = start - sign * 4 * n + k
        assert_eq(g.lonlat_to_ring(p), index)
        assert_eq(g.lonlat_to_nested(p), g.ring_to_nested(index))
      }
    }
  }
}

///|
test "nearby observations on either side of a rotated vertex remain distinct" {
  let g = Grid::new(4)
  let pts = [LonLat::degrees(247.5, 1.0e-14), LonLat::degrees(247.5, -1.0e-14)]
  let stats = Catalog::new(g, pts, 2).bin_values(
    [Some(10.0), Some(20.0)],
    [1.0, 1.0],
    192,
  )
  for (id, mean) in [(123, 10.0), (120, 20.0)] {
    assert_eq(stats.counts().get(id), Some(1.0))
    assert_eq(stats.means().get(id), Some(mean))
    assert_eq(stats.variances().get(id), Some(0.0))
  }
  assert_eq(stats.counts().get(121), Some(0.0))
  assert_eq(g.lonlat_to_ring(LonLat::degrees(247.49999999999997, 0.0)), 98)
}

///|
test "large finite radian inputs use full precision argument reduction" {
  let g = Grid::new(2)
  for
    (x, ref_lon) in [
      (1.0e16, 2.2474252491623665),
      (1.0e30, 3.1322610492283265),
      (-1.0e30, 3.1509242579512597),
      (1.0e99, 0.03055441334901932),
      (1.0e300, 4.099312823027354),
      (1.7976931348623157e308, 3.136630678439006),
    ] {
    let p = LonLat::new(x, 0.21)
    assert_true((p.longitude() - ref_lon).abs() < 1.0e-15)
    let region = LonLatBox::new(x, 0.5, -1.0, 1.0)
    assert_true(region.contains(p))
    assert_true(region.contains(LonLat::new(ref_lon + 0.25, 0.0)))
    assert_false(region.contains(LonLat::new(ref_lon + 0.75, 0.0)))
  }
  let p = LonLat::new(1.0e16, 0.21)
  assert_eq(g.lonlat_to_ring(p), 15)
  assert_eq(g.lonlat_to_nested(p), 4)
}

///|
test "exact half-sine latitudes assign equatorial vertices consistently at every level" {
  for level in 2..<14 {
    let g = Grid::from_level(level)
    let n = g.nside()
    for (r, lat) in [(5 * n / 4, 30.0), (11 * n / 4, -30.0)] {
      let ring = g.ring_info(r)
      let shifted = ring.first_longitude() != 0.0
      let start = if shifted { 0 } else { 1 }
      for offset in [0, n, 2 * n, 3 * n] {
        let lon = (2 * offset + start).to_double() * 45.0 / n.to_double()
        let px = ring.start() + offset + start
        for
          a in [
            LonLat::degrees(lon, lat),
            LonLat::new(lon * (@math.PI / 180.0), lat * (@math.PI / 180.0)),
          ] {
          assert_eq(g.lonlat_to_ring(a), px)
          assert_eq(g.lonlat_to_nested(a), g.ring_to_nested(px))
        }
      }
    }
  }
}

///|
test "immediately beyond a latitude vertex keeps a masked observation in the next row" {
  let g = Grid::new(8)
  let q = LonLat::degrees(0.0, 30.000000000000004)
  assert_eq(g.lonlat_to_nested(q), 319)
  let m = Catalog::new(g, [q], 1).bin_values([Some(12.0)], [2.0], 768).sums()
  let mask = g.query_box(LonLatBox::degrees(359.0, 2.0, -90.0, 90.0), 768, 2000)
  assert_eq(m.masked(mask.reorder(Nested, 768)).summary().unwrap().sum(), 24.0)
  for level in 2..<14 {
    let grid = Grid::from_level(level)
    let n = grid.nside()
    for sign in [-1, 1] {
      let row = 2 * n - sign * 3 * n / 4
      let x = if n == 4 { 45.0 / n.to_double() } else { 0.0 }
      for delta in [-1, 1] {
        let y = (30.0.reinterpret_as_int64() + delta.to_int64()).reinterpret_as_double()
        let p = LonLat::degrees(x, sign.to_double() * y)
        assert_eq(
          grid.pixel_ring(grid.lonlat_to_ring(p)).number(),
          row - sign * delta,
        )
        assert_eq(grid.vector_to_nested(p.vector()), grid.lonlat_to_nested(p))
      }
    }
  }
}

///|
test "degree edge decisions match independent high precision projection in belt and caps" {
  let grid = Grid::new(4)
  // For these binary64 inputs, 60-decimal-digit sine gives values strictly
  // below 2/3, above 1/3 and below 11/12 respectively. In the cap at 45
  // degrees each local coordinate is 2*sqrt(3*(1-z)), just above one.
  for
    (x, y, face, a, b) in [
      (0.0, 41.810314895778596, 4, 3, 3),
      (0.0, 19.47122063449069, 4, 3, 3),
      (45.0, 66.44353569089877, 0, 2, 2),
    ] {
    for j in 0..<4 {
      let p = LonLat::degrees(x + 90.0 * j.to_double(), y)
      let target = grid.face_pixel(FaceXY::new(grid, face + j, a, b))
      assert_eq(grid.lonlat_to_nested(p), target)
      assert_eq(grid.lonlat_to_ring(p), grid.nested_to_ring(target))
      let sub = Grid::new(8)
      assert_eq(sub.lonlat_to_nested(p) / 4, target)
    }
  }
}

///|
test "signed western grid meridians retain both neighbours in the input unit" {
  for level in 1..<14 {
    let g = Grid::from_level(level)
    let n = g.nside()
    let start = 6 * n * n - 2 * n
    for k in 1..<(4 * n) {
      let phase = k.to_double() / n.to_double()
      let degrees = -phase * 90.0
      let radians = -phase * (@math.PI / 2.0)
      for side in [-1L, 0L, 1L] {
        let expected = start + 4 * n - k - (if side > 0L { 1 } else { 0 })
        let d = (degrees.reinterpret_as_int64() + side).reinterpret_as_double()
        let r = (radians.reinterpret_as_int64() + side).reinterpret_as_double()
        for p in [LonLat::degrees(d, 0.0), LonLat::new(r, 0.0)] {
          assert_eq(g.lonlat_to_ring(p), expected)
          assert_eq(g.lonlat_to_nested(p), g.ring_to_nested(expected))
        }
      }
    }
  }
}

///|
test "near the seam the projected latitude can dominate a western displacement" {
  let g = Grid::new(8)
  for sign in [-1, 1] {
    let y = sign.to_double() * 1.0e-14
    for p in [LonLat::degrees(-1.0e-15, y), LonLat::new(-1.0e-17, y * 0.01)] {
      let expected = 368 - sign * 32
      assert_eq(g.lonlat_to_ring(p), expected)
      assert_eq(g.lonlat_to_nested(p), g.ring_to_nested(expected))
    }
    assert_eq(g.lonlat_to_ring(LonLat::degrees(-1.0e-13, y)), 399)
  }
}

///|
test "projection reduces a negative longitude before converting its unit" {
  let g = Grid::new(2)
  let a = LonLat::degrees(-1.0e-14, 5.0e-14)
  let unit = @math.PI / 180.0
  let b = LonLat::new(-1.0e-14 * unit, 5.0e-14 * unit)
  assert_eq(a.separation(b), 0.0)
  for p in [a, b] {
    assert_eq(g.lonlat_to_nested(p), 19)
    assert_eq(g.lonlat_to_ring(p), g.nested_to_ring(19))
  }
}

///|
test "exact decimal projections stay in the same pixel across oblique seams" {
  let g = Grid::new(2)
  for
    (x, y) in [
      (359.999987134, 0.000010921),
      (179.999921739, 0.000066430),
      (269.999908873, 0.000077351),
      (359.999908873, 0.000077351),
    ] {
    let p = LonLat::degrees(x, y)
    let q = LonLat::new(p.longitude(), p.latitude())
    assert_eq(p, q)
    assert_eq(g.index(p, Nested), g.index(q, Nested))
    assert_eq(g.index(p, Ring), g.index(q, Ring))
    assert_eq(g.vector_to_nested(p.vector()), g.vector_to_nested(q.vector()))
    assert_eq(Catalog::new(g, [p, q], 2).occupied_pixels(), 1)
    assert_eq(Catalog::new(g, [p], 1).count_map(48).sample(q), Some(1.0))
  }
}

///|
test "catalogs do not split a published knot on finer grids" {
  let g = Grid::new(2)
  let h = Grid::new(4)
  let p = g.ring_center(12)
  let q = LonLat::degrees(0.0, p.latitude_degrees())
  assert_eq(p.separation(q), 0.0)
  assert_eq(h.index(p, Nested), h.index(q, Nested))
  assert_eq(Catalog::new(h, [p, q], 2).occupied_pixels(), 1)
  for level in 0..<13 {
    let coarse = Grid::from_level(level)
    let n = coarse.nside()
    let fine = Grid::from_level(level + 1)
    for r in [1, n, n + n / 2, 2 * n, 3 * n, 4 * n - 1] {
      let ring = coarse.ring_info(r)
      for j in [0, ring.count() / 4, ring.count() - 1] {
        let center = coarse.ring_center(ring.start() + j)
        let d = LonLat::degrees(
          center.longitude_degrees(),
          center.latitude_degrees(),
        )
        let a = LonLat::new(center.longitude(), center.latitude())
        for copy in [a, d] {
          assert_eq(center.separation(copy), 0.0)
          assert_eq(fine.index(center, Ring), fine.index(copy, Ring))
          assert_eq(
            fine.vector_to_nested(center.vector()),
            fine.vector_to_nested(copy.vector()),
          )
        }
      }
    }
  }
}

///|
test "polar rational longitudes retain the same child on every finer grid" {
  let g = Grid::new(32)
  for id in [1275, 11063] {
    let p = g.ring_center(id)
    let d = LonLat::degrees(p.longitude_degrees(), p.latitude_degrees())
    let a = LonLat::new(p.longitude(), p.latitude())
    for level in 6..<14 {
      let fine = Grid::from_level(level)
      for q in [d, a] {
        assert_eq(p, q)
        assert_eq(fine.index(p, Nested), fine.index(q, Nested))
      }
    }
  }
}
