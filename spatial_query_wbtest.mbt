///|
test "hierarchical disc remains exact at nside8192 with small work budget" {
  let g = Grid::new(8192)
  for p in [0, 67108863, 268435456, 536870912, 805306367] {
    let center = g.nested_center(p)
    let found = g.search_disc(center, 0.0, 10, 1500)
    assert_eq(found.pixels().pixels(10), [p])
    assert_true(found.visited() < 1500)
  }
}

///|
test "center search and closed-disc overlap have separate contracts" {
  let g = Grid::new(8)
  let center = g.pixel_position(42, 0.0, 0.0)
  let centers = g.search_disc(center, 0.0, g.npix(), 10000).pixels()
  let coarse = g.cover_disc(center, 0.0, 0, g.npix(), 10000)
  let refined = g.cover_disc(center, 0.0, 4, g.npix(), 100000)
  assert_true(coarse.pixels().contains(42))
  assert_true(refined.pixels().contains(42))
  assert_eq(centers.count(), 0)
  assert_true(refined.pixels().difference(coarse.pixels()).count() == 0)
  assert_eq(refined.interior().count(), 0)
}

///|
test "convex polygons wind both ways and reject ambiguous geometry" {
  let vs = [
    LonLat::degrees(350.0, -10.0),
    LonLat::degrees(10.0, -10.0),
    LonLat::degrees(10.0, 10.0),
    LonLat::degrees(350.0, 10.0),
  ]
  let p = SphericalPolygon::new(vs, 10)
  let q = SphericalPolygon::new([vs[3], vs[2], vs[1], vs[0]], 10)
  assert_true(p.contains(LonLat::degrees(0.0, 0.0)))
  assert_true(!p.contains(LonLat::degrees(180.0, 0.0)))
  let g = Grid::new(16)
  assert_eq(
    g.query_polygon(p, 1000, 10000).pixels(1000),
    g.query_polygon(q, 1000, 10000).pixels(1000),
  )
  for
    bad in [
      [],
      [vs[0], vs[1]],
      [vs[0], vs[0], vs[2]],
      [vs[0], vs[2], vs[1], vs[3]],
      [
        LonLat::degrees(0.0, 0.0),
        LonLat::degrees(180.0, 0.0),
        LonLat::degrees(0.0, 30.0),
      ],
    ] {
    assert_true(
      try {
        SphericalPolygon::new(bad, 10) |> ignore
        false
      } catch {
        _ => true
      },
    )
  }
  assert_true(
    try {
      SphericalPolygon::new(vs, 3) |> ignore
      false
    } catch {
      ResourceLimit => true
      _ => false
    },
  )
}

///|
test "polygon footprint covers its vertices and all accepted center cells" {
  let vertices = [
    LonLat::degrees(350.0, -8.0),
    LonLat::degrees(20.0, -10.0),
    LonLat::degrees(15.0, 17.0),
  ]
  let p = SphericalPolygon::new(vertices, 10)
  let g = Grid::new(16)
  let cover = g.cover_polygon(p, 3, g.npix(), 100000)
  for v in vertices {
    assert_true(cover.pixels().contains(g.lonlat_to_nested(v)))
  }
  let centers = g.query_polygon(p, g.npix(), 100000)
  assert_eq(centers.difference(cover.pixels()).count(), 0)
  assert_eq(cover.interior().difference(centers).count(), 0)
  assert_eq(cover.interior().intersection(cover.boundary()).count(), 0)
  assert_eq(
    cover.interior().union(cover.boundary()).count(),
    cover.pixels().count(),
  )
  let refined = g.cover_polygon(p, 4, g.npix(), 1000000)
  assert_eq(refined.pixels().difference(cover.pixels()).count(), 0)
}

///|
test "region budgets reject incomplete results and invalid refinement" {
  let g = Grid::new(8)
  let center = LonLat::degrees(0.0, 0.0)
  assert_true(
    try {
      g.search_disc(center, 0.2, 0, 10000) |> ignore
      false
    } catch {
      ResourceLimit => true
      _ => false
    },
  )
  assert_true(
    try {
      g.cover_disc(center, 0.2, 1, 1000, 0) |> ignore
      false
    } catch {
      ResourceLimit => true
      _ => false
    },
  )
  assert_true(
    try {
      g.cover_disc(center, 0.2, 11, 1000, 10000) |> ignore
      false
    } catch {
      InvalidOrder(_) => true
      _ => false
    },
  )
  let full = g.cover_disc(center, @math.PI, 0, g.npix(), 10000)
  assert_eq(full.pixels().count(), g.npix())
}

///|
test "bounding-cap tree cones prune actual source candidates" {
  let points : Array[LonLat] = []
  // Deterministic equal-area sky sequence, not a single clustered demo.
  for i = 0; i < 12000; i = i + 1 {
    points.push(
      LonLat::new(
        i.to_double() * 2.399963229728653,
        @math.asin(1.0 - 2.0 * (i.to_double() + 0.5) / 12000.0),
      ),
    )
  }
  let c = Catalog::new(Grid::new(64), points, 12000)
  let center = points[6000]
  let result = c.search_cone(center, 0.02, 100, 1000)
  let ids = result.hits().map(h => h.index())
  for i = 0; i < points.length(); i = i + 1 {
    assert_eq(ids.contains(i), center.separation(points[i]) <= 0.02)
  }
  assert_true(result.tested_sources() < 120)
  assert_true(result.visited_nodes() < 500)
  assert_true(
    try {
      c.search_cone(center, 0.02, 100, 0) |> ignore
      false
    } catch {
      ResourceLimit => true
      _ => false
    },
  )
  assert_eq(
    Catalog::new(Grid::new(1), [], 0)
    .search_cone(center, 0.0, 0, 0)
    .hits()
    .length(),
    0,
  )
}

///|
test "near-antipodal meridian edge agrees with subdivision at the north pole" {
  let g = Grid::new(8192)
  let pole = LonLat::degrees(0.0, 90.0)
  for
    (x, pixel, inside) in [
      (49.227783203125, 57301674, true),
      (49.715087890625, 57301398, false),
    ] {
    let a = LonLat::degrees(x, 0.0)
    let c = LonLat::degrees(x + 90.0, 0.0)
    let b = LonLat::degrees(x + 180.0, 7.0e-11)
    let center = g.nested_center(pixel)
    // The closing meridian divides these northern points by longitude.
    assert_eq(center.longitude() > a.longitude(), inside)
    assert_true(center.latitude() > 0.0)
    for vertices in [[a, c, b], [b, c, a], [a, c, b, pole]] {
      let poly = SphericalPolygon::new(vertices, 4)
      assert_eq(poly.contains(center), inside)
      assert_eq(poly.vertices(), vertices)
    }
    let cover = g.cover_polygon(
      SphericalPolygon::new([a, c, b], 3),
      0,
      g.npix(),
      10000000,
    )
    assert_true(cover.pixels().contains(pixel))
    assert_false(cover.interior().contains(pixel))
  }
}

///|
test "a short collinear meridian edge preserves the same closed convex polygon" {
  for x in [0.0, 37.0, 123.0, 359.0] {
    let a = LonLat::degrees(x, 20.0)
    let b = LonLat::degrees(x, 20.1)
    let c = LonLat::degrees(x, 50.0)
    let d = LonLat::degrees(x - 20.0, 50.0)
    let e = LonLat::degrees(x - 20.0, 20.0)
    let plain = SphericalPolygon::new([a, c, d, e], 4)
    for vs in [[a, b, c, d, e], [e, d, c, b, a]] {
      let split = SphericalPolygon::new(vs, 5)
      assert_true(split.contains(b))
      assert_true(split.contains(LonLat::degrees(x - 5.0, 35.0)))
      assert_false(split.contains(LonLat::degrees(x + 0.001, 35.0)))
      let g = Grid::new(8)
      assert_eq(
        g.query_polygon(split, 768, 2000).pixels(768),
        g.query_polygon(plain, 768, 2000).pixels(768),
      )
    }
  }
}

///|
test "vertices in opposite polar caps give the same region in both windings" {
  let g = Grid::new(1)
  // High precision Cartesian halfspaces exclude centers 0 and 8 by >1e-7.
  // The two near-antipodes here differ by only 45 degrees in longitude.
  for sign in [1.0, -1.0] {
    let a = LonLat::degrees(14.63881, sign * 89.99999999)
    let b = LonLat::degrees(59.63881, -sign * 89.99999998)
    let c = LonLat::degrees(135.0, 0.0)
    for vs in [[a, b, c], [c, b, a], [b, a, c], [c, a, b]] {
      let poly = SphericalPolygon::new(vs, 3)
      assert_eq(g.query_polygon(poly, 12, 12).pixels(12), [5])
      for p = 0; p < 12; p = p + 1 {
        assert_eq(poly.contains(g.nested_center(p)), p == 5)
      }
    }
  }
}

///|
test "rotated meridian arcs contain their pole and select the correct hemisphere" {
  for i in 0..<180 {
    let x = i.to_double()
    let a = LonLat::degrees(x, 0.0)
    for sign in [-1.0, 1.0] {
      let pole = LonLat::degrees(0.0, sign * 90.0)
      let b = LonLat::degrees(x + 180.0, sign * 6.0e-11)
      let c = LonLat::degrees(x - 90.0, 0.0)
      let inside = LonLat::degrees(x - 90.0, sign * 89.9999)
      let outside = LonLat::degrees(x + 90.0, sign * 89.9999)
      for vertices in [[a, b, c], [c, b, a], [a, pole, b, c]] {
        let poly = SphericalPolygon::new(vertices, 4)
        assert_true(poly.contains(pole))
        assert_true(poly.contains(inside))
        assert_false(poly.contains(outside))
      }
    }
  }
}

///|
test "subdividing a rotated meridian at the pole preserves selection and cover" {
  let g = Grid::new(64)
  let a = LonLat::degrees(1.0, 0.0)
  let b = LonLat::degrees(181.0, 1.0)
  let c = LonLat::degrees(271.0, 0.0)
  let pole = LonLat::degrees(0.0, 90.0)
  let plain = SphericalPolygon::new([a, b, c], 3)
  let split = SphericalPolygon::new([a, pole, b, c], 4)
  let found = g.query_polygon(plain, g.npix(), 100000)
  let expected = g.query_polygon(split, g.npix(), 100000)
  for p in [2991, 11183] {
    assert_true(found.contains(p))
  }
  assert_eq(found.ranges(), expected.ranges())
  let cover = g.cover_polygon(plain, 0, g.npix(), 100000)
  assert_eq(expected.difference(cover.pixels()).count(), 0)
  assert_eq(cover.interior().difference(expected).count(), 0)
}

///|
test "a wrapped half turn survives degree reduction and exact radian reconstruction" {
  let pole = LonLat::degrees(0.0, 90.0)
  for i in 0..<3600 {
    let x = i.to_double() / 10.0
    let a = LonLat::degrees(x, 0.0)
    let b = LonLat::degrees((i + 1800).to_double() / 10.0, 1.0e-9)
    let c = LonLat::degrees(x - 90.0, 0.0)
    let p = SphericalPolygon::new([a, b, c], 3)
    assert_true(p.contains(pole))
    let raw = [a, b, c].map(pt => LonLat::new(pt.longitude(), pt.latitude()))
    // x - 90 can be off the decimal grid (e.g. 58.2 - 90). Its
    // canonical projection round-trips, not necessarily its low bits.
    assert_eq(raw[2].longitude(), c.longitude())
    assert_eq(raw[2].latitude(), c.latitude())
    let exact = LonLat::degrees((i - 900).to_double() / 10.0, 0.0)
    let copy = LonLat::new(exact.longitude(), exact.latitude())
    assert_eq([raw[0], raw[1], copy], [a, b, exact])
    assert_true(SphericalPolygon::new(raw, 3).contains(pole))
  }
}

///|
test "an actual near antipodal tilt keeps its sign and is not a meridian" {
  let pole = LonLat::degrees(0.0, 90.0)
  let a = LonLat::degrees(1.0, 0.0)
  let c = LonLat::degrees(271.0, 0.0)
  let x = 181.0.reinterpret_as_int64()
  for delta in [-1L, 1L] {
    let b = LonLat::degrees((x + delta).reinterpret_as_double(), 1.0e-10)
    // (a cross b).z has the sign of sin(lonB - lonA). The western
    // witness c lies on the positive side of this oriented edge.
    for vs in [[a, b, c], [c, b, a]] {
      let poly = SphericalPolygon::new(vs, 3)
      assert_eq(poly.contains(pole), delta < 0L)
    }
  }
}

///|
test "near antipodal tilt survives a change at the smaller longitude" {
  let pole = LonLat::degrees(0.0, 90.0)
  let b = LonLat::degrees(181.0, 1.0e-10)
  let c = LonLat::degrees(271.0, 0.0)
  for k in [-1L, 1L] {
    let a = LonLat::degrees(
      (1.0.reinterpret_as_int64() + k).reinterpret_as_double(),
      0.0,
    )
    for vs in [[a, b, c], [c, b, a]] {
      assert_eq(SphericalPolygon::new(vs, 3).contains(pole), k > 0L)
    }
  }
}

///|
test "near antipodal signed meridians classify both hemispheres without seam loss" {
  // The limiting latitude at longitude -90 is atan(tan(6e-11 deg) /
  // sin(1e-12 deg)) = 89.0451587461... degrees. Compare points on both
  // sides of that latitude, then mirror the geometry and reverse winding.
  let g = Grid::new(8192)
  for sign in [-1.0, 1.0] {
    for side in [-1.0, 1.0] {
      let a = LonLat::degrees(side * 1.0e-12, 0.0)
      let b = LonLat::degrees(180.0, sign * 6.0e-11)
      let c = LonLat::degrees(side * 90.0, 0.0)
      let yes = LonLat::degrees(side * 90.0, sign * 89.042)
      let no = LonLat::degrees(side * 90.0, sign * 89.049)
      let pixel = g.index(yes, Nested)
      for vertices in [[a, b, c], [c, b, a]] {
        let poly = SphericalPolygon::new(vertices, 3)
        assert_true(poly.contains(yes))
        assert_false(poly.contains(no))
        assert_true(poly.contains(g.nested_center(pixel)))
      }
    }
  }
}

///|
test "high resolution polygon coverage keeps a west-of-zero interior center" {
  let g = Grid::new(8192)
  let poly = SphericalPolygon::new(
    [
      LonLat::degrees(-1.0e-12, 0.0),
      LonLat::degrees(180.0, 6.0e-11),
      LonLat::degrees(-90.0, 0.0),
    ],
    3,
  )
  let p = 268418026
  assert_eq(g.index(LonLat::degrees(-90.0, 89.042), Nested), p)
  assert_true(g.query_polygon(poly, g.npix(), 10000000).contains(p))
  assert_true(g.cover_polygon(poly, 0, g.npix(), 10000000).pixels().contains(p))
}

///|
test "east and west mirrors of a near-polar triangle have equal area in pixels" {
  let g = Grid::new(256)
  let counts = []
  for s in [-1.0, 1.0] {
    let poly = SphericalPolygon::new(
      [
        LonLat::degrees(s * 3.0e-10, 0.0),
        LonLat::degrees(180.0, 2.0e-10),
        LonLat::degrees(s * 90.0, 0.0),
      ],
      3,
    )
    let pixels = g.query_polygon(poly, g.npix(), 1000000)
    if s < 0.0 {
      assert_true(pixels.contains(g.ring_to_nested(175360)))
    }
    counts.push(pixels.count())
  }
  assert_eq(counts[0], counts[1])
}
