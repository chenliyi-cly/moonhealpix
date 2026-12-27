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

///|
test "rational meridians away from their own rings preserve near antipodal polygons" {
  let g = Grid::new(32)
  let north = LonLat::degrees(0.0, 90.0)
  for k in [7, 11, 19, 33, 113, 745, 1023] {
    let x = 45.0 / k.to_double()
    let p = LonLat::degrees(x, 0.0)
    let q = LonLat::new(p.longitude(), 0.0)
    let b = LonLat::degrees(180.0 + x, 1.0e-10)
    let c = LonLat::degrees(90.0, 0.0)
    let left = SphericalPolygon::new([p, b, c], 3)
    let right = SphericalPolygon::new([q, b, c], 3)
    assert_eq(p.separation(q), 0.0)
    assert_eq(left.contains(north), right.contains(north))
    let l = g.query_polygon(left, g.npix(), 200000)
    let r = g.query_polygon(right, g.npix(), 200000)
    assert_eq(l.count(), r.count())
    for i in 0..<g.npix() {
      assert_eq(l.contains(i), r.contains(i))
    }
  }
}

///|
test "a rounded radian half turn cannot erase the tilt of a degree neighbour" {
  let pole = LonLat::degrees(0.0, 90.0)
  for i in 1..<180 {
    let x = i.to_double()
    let b = LonLat::degrees(x + 180.0, 1.0e-10)
    for step in [-1L, 1L] {
      let a = LonLat::degrees(
        (x.reinterpret_as_int64() + step).reinterpret_as_double(),
        0.0,
      )
      for offset in [-90.0, 90.0] {
        let c = LonLat::degrees(x + offset, 0.0)
        // The sign of sin(lonB - lonA) changes at exactly x. Neither
        // neighbour is on the boundary, so only one triangle owns the pole.
        for vs in [[a, b, c], [c, b, a]] {
          assert_eq(
            SphericalPolygon::new(vs, 3).contains(pole),
            (step > 0L) == (offset < 0.0),
            msg="x=\{x} step=\{step} offset=\{offset}",
          )
        }
      }
    }
  }
}

///|
test "polar edge with a two to one colatitude ratio crosses west of 90 degrees" {
  let g = Grid::new(1)
  // The equatorial crossing is 26.56504 + atan(2) in degrees, within
  // O(1e-18) degrees for these polar offsets. It lies west of pixel 5.
  let a = LonLat::degrees(26.56504, 89.999999997)
  let b = LonLat::degrees(116.56504, -89.999999994)
  let c = LonLat::degrees(206.56504, 0.0)
  for vs in [[a, b, c], [c, b, a]] {
    let shape = SphericalPolygon::new(vs, 3)
    assert_true(shape.contains(g.nested_center(5)))
    assert_eq(g.query_polygon(shape, 12, 1000).pixels(12), [1, 5, 6, 9])
    assert_eq(g.search_polygon(shape, 12, 1000).pixels().pixels(12), [
      1, 5, 6, 9,
    ])
  }
}

///|
test "a binary degree half-turn through the pole keeps every interior center" {
  let g = Grid::new(1)
  let x = 135.00006103515625
  let a = LonLat::degrees(x, 0.0)
  let b = LonLat::degrees(x + 180.0, 1.0e-10)
  let c = LonLat::degrees(x + 90.0, 0.0)
  for vs in [[a, b, c], [c, b, a]] {
    let shape = SphericalPolygon::new(vs, 3)
    assert_true(shape.contains(g.nested_center(3)))
    assert_eq(g.query_polygon(shape, 12, 1000).pixels(12), [2, 3, 6])
    assert_eq(g.search_polygon(shape, 12, 1000).pixels().pixels(12), [2, 3, 6])
  }
}

///|
test "a refined cover cannot drop a pixel straddling the polar meridian" {
  let g = Grid::new(8)
  let x = 89.99981689453125
  let shape = SphericalPolygon::new(
    [
      LonLat::degrees(x, 0.0),
      LonLat::degrees(x + 180.0, 1.0e-10),
      LonLat::degrees(x + 90.0, 0.0),
    ],
    3,
  )
  // The half-turn edge goes through the pole. This point lies strictly
  // between the starting meridian and the third vertex's meridian.
  let p = LonLat::degrees(89.999908447265625, 87.0)
  assert_eq(g.lonlat_to_nested(p), 63)
  assert_true(shape.contains(p))
  assert_true(g.cover_polygon(shape, 10, 768, 1000000).pixels().contains(63))
}

///|
test "reversible half turns and their immediate neighbours keep the polar side" {
  let pole = LonLat::degrees(0.0, 90.0)
  for x in [126.18914794921875, 38.622657775878906, 39.0263671875] {
    let b = LonLat::degrees(x + 180.0, 1.0e-10)
    let c = LonLat::degrees(x + 90.0, 0.0)
    for i in [-1L, 0L, 1L] {
      let a = LonLat::degrees(
        (x.reinterpret_as_int64() + i).reinterpret_as_double(),
        0.0,
      )
      let p = LonLat::new(a.longitude(), a.latitude())
      let q = LonLat::new(b.longitude(), b.latitude())
      // The arc hits the pole for an exact half turn. The sign of
      // sin(lonB - lonA) selects the interior for either neighbour.
      for (u, v) in [(a, b), (p, b), (a, q), (p, q)] {
        if u.separation(a) == 0.0 && v.separation(b) == 0.0 {
          for vertices in [[u, v, c], [c, v, u]] {
            assert_eq(
              SphericalPolygon::new(vertices, 3).contains(pole),
              i <= 0L,
            )
          }
        }
      }
    }
  }
}

///|
test "mixed near-antipodal edge excludes the thirty degree pixel in either cap" {
  let g = Grid::new(4)
  for (s, i) in [(1.0, 127), (-1.0, 112)] {
    let a = LonLat::degrees(0.0, s * 60.0)
    let b = LonLat::new(3.1415926535981304, -s * 1.0471975511953944)
    let c = LonLat::degrees(0.0, s * 90.0)
    let reload = LonLat::degrees(b.longitude_degrees(), b.latitude_degrees())
    assert_eq(b.separation(reload), 0.0)
    // Intersecting (a cross b) dot p = 0 with longitude 270 degrees
    // gives an absolute latitude between the two decimal probes below.
    for q in [b, reload] {
      for vertices in [[a, q, c], [c, q, a]] {
        let shape = SphericalPolygon::new(vertices, 3)
        assert_false(shape.contains(LonLat::degrees(270.0, s * 30.00004489)))
        assert_true(shape.contains(LonLat::degrees(270.0, s * 30.00004492)))
        assert_false(shape.contains(g.nested_center(i)))
        assert_false(g.query_polygon(shape, 192, 10000).contains(i))
        assert_false(g.search_polygon(shape, 192, 10000).pixels().contains(i))
      }
    }
  }
}

///|
test "a binary tilt to either side of the antipode preserves polar centers" {
  let g = Grid::new(1)
  let a = LonLat::degrees(0.0, 0.0)
  let dx = 1.0 / 4294967296.0
  for sign in [1.0, -1.0] {
    let c = LonLat::degrees(0.0, sign * 90.0)
    for side in [1.0, -1.0] {
      // At 45 and 135 degrees from A, the absolute edge latitude
      // satisfies tan(lat) = sin(45 deg)*tan(dy)/sin(dx). These two
      // tilts bracket the pixel latitude asin(2/3).
      for h in [5181, 5182] {
        let dy = h.to_double() / 17592186044416.0
        let b = LonLat::degrees(180.0 + side * dx, sign * dy)
        let r = LonLat::new(b.longitude(), b.latitude())
        assert_eq(r.separation(b), 0.0)
        let base = (if sign > 0.0 { 0 } else { 8 }) +
          (if side < 0.0 { 0 } else { 2 })
        let expected = if h == 5182 {
          [4]
        } else if sign > 0.0 {
          [base, base + 1, 4]
        } else {
          [4, base, base + 1]
        }
        for q in [b, r] {
          for vs in [[a, q, c], [c, q, a]] {
            let polygon = SphericalPolygon::new(vs, 3)
            assert_eq(g.query_polygon(polygon, 12, 1000).pixels(12), expected)
            assert_eq(
              g.search_polygon(polygon, 12, 1000).pixels().pixels(12),
              expected,
            )
          }
        }
      }
    }
  }
}
