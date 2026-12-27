///|
test "face geometry is continuous and boundary sampling is bounded" {
  for n in [1, 2, 8, 8192] {
    let g = Grid::new(n)
    for p in [0, g.npix() / 2, g.npix() - 1] {
      let center = g.pixel_position(p, 0.5, 0.5)
      assert_true(center.separation(g.nested_center(p)) < 1.0e-14)
      let points = Cell::new(g, p).boundary(8, 32)
      assert_eq(points.length(), 32)
      for point in points {
        assert_true(finite(point.longitude()) && finite(point.latitude()))
        assert_true(point.latitude().abs() <= @math.PI / 2.0)
      }
    }
  }
  let c = Cell::new(Grid::new(1), 0)
  assert_true(
    try {
      c.boundary(4097, 20000) |> ignore
      false
    } catch {
      _ => true
    },
  )
  assert_true(
    try {
      c.boundary(8, 31) |> ignore
      false
    } catch {
      _ => true
    },
  )
}

///|
test "a child center keeps the same bilinear stencil and strict mask" {
  let g = Grid::new(2)
  let point = Grid::new(1).pixel_position(2, 0.75, 0.25)
  let center = g.nested_center(9)
  // Pixel 10 is the west neighbour in NESTED, the east one in RING.
  for (order, expected) in [(Nested, Some(1.0)), (Ring, None)] {
    let map = ScalarMap::filled(g, order, Some(1.0), g.npix()).with_value(
      10,
      None,
    )
    assert_eq(map.interpolate_bilinear(center), expected)
    assert_eq(
      (
        g.bilinear_interpolation_weights(point, order),
        map.interpolate_bilinear(point),
      ),
      (g.bilinear_interpolation_weights(center, order), expected),
    )
  }
}

///|
test "dyadic positions match descendant centers through every ancestor level" {
  for level in 1..<14 {
    let g = Grid::from_level(level)
    let n = g.nside()
    for face in 0..<12 {
      for
        (x, y) in [
          (0, 0),
          (n - 1, n - 1),
          (n - 1, 0),
          (0, n - 1),
          (n / 3, n / 5),
          (n / 4, n / 2 - 1),
        ] {
        let pixel = g.face_pixel(FaceXY::new(g, face, x, y))
        let child = Cell::new(g, pixel)
        let center = child.center()
        let stencil = g.bilinear_interpolation_weights(center, Nested)
        for depth in 0..<level {
          let parent = child.parent(depth)
          let scale = n / parent.grid().nside()
          let dx = ((x % scale).to_double() + 0.5) / scale.to_double()
          let dy = ((y % scale).to_double() + 0.5) / scale.to_double()
          let point = parent.grid().pixel_position(parent.pixel(), dx, dy)
          assert_eq(point, center)
          assert_eq(g.bilinear_interpolation_weights(point, Nested), stencil)
        }
      }
    }
  }
}

///|
test "only exact same-level centers use the ring projection" {
  for n in [1, 8, 4096, 8192] {
    let g = Grid::new(n)
    let pixel = 3 * n * n - 1
    let c = g.pixel_face(pixel)
    fn check(dx : Double, dy : Double) -> Unit raise {
      let p = g.pixel_position(pixel, dx, dy)
      assert_eq(p.ring_count, 0)
      assert_eq(
        p,
        face_lonlat(g, c.face, c.x.to_double(), c.y.to_double(), dx~, dy~),
      )
    }
    let half_step = 0.5 / (8192 / n).to_double()
    for step in [-1L, 1L] {
      let near_x = (0.75.reinterpret_as_int64() + step).reinterpret_as_double()
      let near_y = (0.25.reinterpret_as_int64() + step).reinterpret_as_double()
      check(near_x, 0.25)
      check(0.75, near_y)
      let near = (half_step.reinterpret_as_int64() + step).reinterpret_as_double()
      check(near, half_step)
    }
    check(half_step / 2.0, half_step / 2.0)
    check(0.5, 0.25)
    check(0.125, 0.75)
    check(0.0, 0.25)
    check(1.0, 0.75)
    check(0.3, 0.7)
  }
}

///|
test "a parent center is also the common vertex of its four descendants" {
  let g = Grid::new(4)
  let f = Grid::new(8)
  let a = g.nested_center(3)
  let b = f.pixel_position(12, 1.0, 1.0)
  let m = ScalarMap::filled(g, Nested, Some(2.0), g.npix()).with_value(1, None)
  assert_eq(m.interpolate_bilinear(a), None)
  assert_eq(m.interpolate_bilinear(b), None)
  assert_eq(Catalog::new(f, [a, b], 2).query_cone(a, 0.0, 2, 128).length(), 2)
  assert_eq(f.lonlat_to_nested(a), f.lonlat_to_nested(b))
  assert_eq(Cell::new(f, 12).boundary(1, 4)[2], a)
}

///|
test "shared dyadic corners retain the same coarser center at every depth" {
  for level in 0..<13 {
    let g = Grid::from_level(level)
    let n = g.nside()
    for face in 0..<12 {
      for k in [0, n * n / 3, n * n - 1] {
        let id = face * n * n + k
        let center = g.nested_center(id)
        let c = g.pixel_face(id)
        for depth in 1..<(14 - level) {
          let f = Grid::from_level(level + depth)
          let s = 1 << depth
          for x in 0..<2 {
            for y in 0..<2 {
              let pos : FaceXY = {
                face,
                x: c.x * s + s / 2 - x,
                y: c.y * s + s / 2 - y,
              }
              let b = f.pixel_position(
                f.face_pixel(pos),
                x.to_double(),
                y.to_double(),
              )
              assert_eq(center, b)
              assert_eq(center.separation(b), 0.0)
            }
          }
        }
      }
    }
  }
}
