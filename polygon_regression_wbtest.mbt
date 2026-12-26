///|
test "wide convex triangle uses a separating hemisphere, not vertex mean" {
  let vertices = [
    LonLat::degrees(-80.0, 0.0),
    LonLat::degrees(80.0, 0.0),
    LonLat::degrees(-79.0, 1.0),
  ]
  let polygon = SphericalPolygon::new(vertices, 3)
  for v in vertices {
    assert_true(polygon.contains(v))
  }
  assert_true(polygon.contains(LonLat::degrees(0.0, 0.2)))
  let reverse = SphericalPolygon::new(
    [vertices[2], vertices[1], vertices[0]],
    3,
  )
  let g = Grid::new(8)
  assert_eq(
    g.query_polygon(polygon, g.npix(), 100000).pixels(g.npix()),
    g.query_polygon(reverse, g.npix(), 100000).pixels(g.npix()),
  )
}

///|
test "non adjacent repeated vertices reject multiple polygon winding" {
  let a = LonLat::degrees(-10.0, -10.0)
  let b = LonLat::degrees(10.0, -10.0)
  let c = LonLat::degrees(0.0, 10.0)
  assert_true(
    try {
      SphericalPolygon::new([a, b, c, a, b, c], 6) |> ignore
      false
    } catch {
      InvalidData => true
      _ => false
    },
  )
}

///|
test "construction and containment share normalized halfspace tolerance" {
  let vertices = [
    LonLat::degrees(0.0, 0.0),
    LonLat::degrees(5.0, 1.0e-11),
    LonLat::degrees(10.0, 0.0),
    LonLat::degrees(0.0, 10.0),
  ]
  assert_true(
    try {
      SphericalPolygon::new(vertices, 4) |> ignore
      false
    } catch {
      InvalidData => true
      _ => false
    },
  )
  let near_edge = [
    LonLat::degrees(0.0, 0.0),
    LonLat::degrees(5.0, 1.0e-14),
    LonLat::degrees(10.0, 0.0),
    LonLat::degrees(0.0, 10.0),
  ]
  let accepted = SphericalPolygon::new(near_edge, 4)
  for v in near_edge {
    assert_true(accepted.contains(v))
  }
}

///|
test "distinct near-equatorial arcs cannot wind twice within the halfspace tolerance" {
  // The arcs 0 -> 120 and 10 -> 130 intersect at the same latitude
  // on the 65 degree meridian. All six supporting planes agree within
  // the floating-point boundary allowance, so vertex checks alone fail.
  for lat in [1.0e-12, -1.0e-12] {
    for offset in [0.0, 37.0, -170.0] {
      for dir in [1.0, -1.0] {
        fn ring(xs : Array[Int32]) -> Array[LonLat] raise HealpixError {
          xs.map(i => LonLat::degrees(offset + dir * i.to_double(), lat))
        }
        let crossed = ring([0, 120, 240, 10, 130, 250])
        assert_true(
          try {
            SphericalPolygon::new(crossed, 6) |> ignore
            false
          } catch {
            InvalidData => true
            _ => false
          },
        )
        let simple = ring([0, 10, 120, 130, 240, 250])
        let polygon = SphericalPolygon::new(simple, 6)
        for v in simple {
          assert_true(polygon.contains(v))
        }
      }
    }
  }
}

///|
test "mixed-unit antipodes keep the true small angle to the opposite meridian" {
  // With b the actual binary64 input, b - 5π/6 is 1.19997502085156e-12.
  // The short arc at -120 degrees reaches atan(tan(1.2e-12)/sin(b-5π/6)),
  // or 45.000596339449 degrees, not the value from subtracting rounded π.
  for side in [1.0, -1.0] {
    for sign in [1.0, -1.0] {
      let a = LonLat::degrees(-30.0 * side, 0.0)
      let b = LonLat::new(2.6179938779926943 * side, sign * 1.2e-12)
      let c = LonLat::degrees(0.0, sign * 90.0)
      for vs in [[a, b, c], [c, b, a]] {
        let p = SphericalPolygon::new(vs, 3)
        let out = LonLat::degrees(-120.0 * side, sign * 44.996)
        assert_false(p.contains(out))
        assert_false(
          p.contains(LonLat::degrees(-120.0 * side, sign * 45.00059633)),
        )
        assert_true(
          p.contains(LonLat::degrees(-120.0 * side, sign * 45.00059635)),
        )
      }
    }
  }
}

///|
test "coordinate equality does not erase the side of a rounded projection" {
  let g = Grid::new(4)
  let p = LonLat::degrees(-22.500000000000004, 0.0)
  let q = LonLat::degrees(p.longitude_degrees(), 0.0)
  assert_eq(p.longitude(), q.longitude())
  assert_eq(g.lonlat_to_nested(p), 74)
  assert_eq(g.lonlat_to_nested(q), 73)
  assert_true(p != q)
  let restored = p.vector().lonlat()
  assert_eq(restored, p)
  assert_eq(g.lonlat_to_nested(restored), 74)
  assert_eq(p.separation(restored), 0.0)
  assert_true(p.separation(q) > 0.0)
  assert_eq(LonLat::degrees(-22.5, 0.0), q)
  let west = LonLat::new(-1.0e-17, 0.0)
  assert_true(west != LonLat::new(west.longitude(), 0.0))
  assert_true(
    LonLat::degrees(247.50000000000003, 0.0) != LonLat::degrees(247.5, 0.0),
  )
}

///|
test "mixed latitude cancellation does not rotate a near antipodal edge" {
  // At -90 degrees the boundary has tan(lat) =
  // (sin(a+b)-sin(a)cos(b)(1-cos(t)))/(cos(a)cos(b)sin(t)),
  // t = longitude excess over 180. With the actual binary inputs the
  // boundary is 52.64125865203 degrees in the northern configuration.
  for sign in [1.0, -1.0] {
    let a = LonLat::degrees(0.0, sign * 30.0)
    let b = LonLat::new(3.141592653591015, sign * -0.5235987755970988)
    let c = LonLat::degrees(0.0, sign * 90.0)
    for vs in [[a, b, c], [c, b, a]] {
      let p = SphericalPolygon::new(vs, 3)
      assert_false(p.contains(LonLat::degrees(-90.0, sign * 52.641258642)))
      assert_true(p.contains(LonLat::degrees(-90.0, sign * 52.641258662)))
    }
  }
}

///|
test "negative radian neighbours are not the exact signed dyadic meridian" {
  let g = Grid::new(8192)
  let d = 0.966796875
  let a = LonLat::degrees(-d, 0.0)
  let b = LonLat::new(-deg_to_rad(d), 0.0)
  assert_eq(a.longitude(), b.longitude())
  assert_eq(g.lonlat_to_nested(a), 307586666)
  assert_eq(g.lonlat_to_nested(b), 307586709)
  assert_true(a != b)
  for k in 0..<32768 {
    let x = k.to_double() * 90.0 / 8192.0
    for sign in [1.0, -1.0] {
      let source = LonLat::degrees(sign * x, 0.0)
      let raw = LonLat::new(sign * deg_to_rad(x), 0.0)
      if source == raw {
        assert_eq(g.lonlat_to_nested(source), g.lonlat_to_nested(raw))
      }
    }
  }
}
