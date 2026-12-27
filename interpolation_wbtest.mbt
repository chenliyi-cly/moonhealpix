// SPDX-License-Identifier: BSD-3-Clause

///|
fn interpolation_assert_oracle(
  grid : Grid,
  ordering : Ordering,
  lon : Double,
  lat : Double,
  expected_pixels : Array[Int32],
  expected_weights : Array[Double],
  expected_value : Double,
) -> Unit raise {
  let point = LonLat::new(lon, lat)
  let (pixels, weights) = grid.bilinear_interpolation_weights(point, ordering)
  assert_eq(pixels.length(), 4)
  assert_eq(weights.length(), 4)
  let tolerance = if grid.nside() == 8192 { 2.0e-11 } else { 2.0e-12 }
  let mut total = 0.0
  let mut value = 0.0
  for i = 0; i < 4; i = i + 1 {
    assert_true(pixels[i] >= 0 && pixels[i] < grid.npix())
    assert_true(finite(weights[i]) && weights[i] >= 0.0 && weights[i] <= 1.0)
    total = total + weights[i]
    value = value +
      weights[i] *
      (
        @math.sin(pixels[i].to_double() * 0.17) +
        @math.cos(pixels[i].to_double() * 0.031)
      )
  }
  assert_true((total - 1.0).abs() < 1.0e-14)
  // At exact boundaries independent trig implementations can select the
  // other zero-weight corner, or reverse the two members of a pair. Compare
  // the sparse operator in both directions, not the incidental slot order.
  for k = 0; k < 8; k = k + 1 {
    let pixel = if k < 4 { pixels[k] } else { expected_pixels[k - 4] }
    let mut actual = 0.0
    let mut expected = 0.0
    for i = 0; i < 4; i = i + 1 {
      if pixels[i] == pixel {
        actual = actual + weights[i]
      }
      if expected_pixels[i] == pixel {
        expected = expected + expected_weights[i]
      }
    }
    assert_true(
      (actual - expected).abs() < tolerance,
      msg="oracle stencil nside=\{grid.nside()} lon=\{lon} lat=\{lat} pixel=\{pixel} actual=\{actual} expected=\{expected}",
    )
  }
  assert_true(
    (value - expected_value).abs() < 4.0 * tolerance,
    msg="oracle value nside=\{grid.nside()} lon=\{lon} lat=\{lat} actual=\{value} expected=\{expected_value}",
  )
  // Full scalar-map path on bounded grids, sparse stencil only at nside8192.
  if grid.nside() <= 16 {
    let values = Array::make(grid.npix(), Some(0.0))
    for i = 0; i < grid.npix(); i = i + 1 {
      values[i] = Some(
        @math.sin(i.to_double() * 0.17) + @math.cos(i.to_double() * 0.031),
      )
    }
    let map = ScalarMap::new(grid, ordering, values, grid.npix())
    assert_true(
      (map.interpolate_bilinear(point).unwrap() - expected_value).abs() <
      4.0 * tolerance,
    )
  }
}

///|
fn interpolation_assert_missing(
  nside : Int32,
  ordering : Ordering,
  lon : Double,
  lat : Double,
  missing : Int32,
) -> Unit raise {
  let grid = Grid::new(nside)
  let map = ScalarMap::filled(grid, ordering, Some(1.0), grid.npix()).with_value(
    missing,
    None,
  )
  assert_true(
    map.interpolate_bilinear(LonLat::new(lon, lat)) == None,
    msg="missing oracle nside=\{nside} lon=\{lon} lat=\{lat} missing=\{missing}",
  )
}

///|
test "interpolation poles, constants, missing slots and wrapping" {
  for n in [1, 2, 4, 16, 8192] {
    let g = Grid::new(n)
    for ordering in [Ring, Nested] {
      for lat in [-@math.PI / 2.0, @math.PI / 2.0] {
        for lon in [0.0, 0.7, @math.PI, 6.2] {
          let (pixels, weights) = g.bilinear_interpolation_weights(
            LonLat::new(lon, lat),
            ordering,
          )
          for i = 0; i < 4; i = i + 1 {
            assert_eq(weights[i], 0.25)
            for j = 0; j < i; j = j + 1 {
              assert_true(pixels[i] != pixels[j])
            }
            let ring_pixel = g.convert(pixels[i], ordering, Ring)
            assert_true(
              if lat > 0.0 {
                ring_pixel < 4
              } else {
                ring_pixel >= g.npix() - 4
              },
            )
          }
        }
      }
    }
  }
  let g = Grid::new(4)
  for ordering in [Ring, Nested] {
    let map = ScalarMap::filled(g, ordering, Some(7.0), g.npix())
    for
      point in [
        LonLat::new(0.0, 0.0),
        LonLat::new(0.3, 0.27),
        LonLat::degrees(43.0, 90.0),
        LonLat::degrees(317.0, -90.0),
      ] {
      assert_true(
        (map.interpolate_bilinear(point).unwrap() - 7.0).abs() < 2.0e-15,
      )
      let (pixels, _) = g.bilinear_interpolation_weights(point, ordering)
      for pixel in pixels {
        assert_eq(map.with_value(pixel, None).interpolate_bilinear(point), None)
      }
    }
    let center = g.center(17, ordering)
    let (pixels, weights) = g.bilinear_interpolation_weights(center, ordering)
    let mut zero_count = 0
    for i = 0; i < 4; i = i + 1 {
      if weights[i] == 0.0 {
        zero_count = zero_count + 1
        assert_eq(
          map.with_value(pixels[i], None).interpolate_bilinear(center),
          None,
        )
      }
    }
    assert_true(zero_count > 0)
    assert_eq(
      ScalarMap::filled(g, ordering, None, g.npix()).interpolate_bilinear(
        center,
      ),
      None,
    )
  }
  let point = LonLat::new(0.3, 0.27)
  let (_, original) = g.bilinear_interpolation_weights(point, Ring)
  let (_, wrapped) = g.bilinear_interpolation_weights(
    LonLat::new(0.3 + 2.0 * @math.PI, 0.27),
    Ring,
  )
  for i = 0; i < 4; i = i + 1 {
    assert_true((original[i] - wrapped[i]).abs() < 1.0e-14)
  }
}

///|
test "interpolation physical map invariant under ordering" {
  let g = Grid::new(16)
  let ring_data = Array::make(g.npix(), Some(0.0))
  let nested_data = Array::make(g.npix(), Some(0.0))
  for p = 0; p < g.npix(); p = p + 1 {
    let value = Some(@math.sin(p.to_double() * 0.37))
    ring_data[p] = value
    nested_data[g.ring_to_nested(p)] = value
  }
  let ring_map = ScalarMap::new(g, Ring, ring_data, g.npix())
  let nested_map = ScalarMap::new(g, Nested, nested_data, g.npix())
  for
    point in [
      LonLat::new(0.1, 0.2),
      LonLat::new(6.28, -0.7),
      LonLat::degrees(17.0, 90.0),
      LonLat::degrees(73.0, -90.0),
    ] {
    assert_eq(
      ring_map.interpolate_bilinear(point),
      nested_map.interpolate_bilinear(point),
    )
  }
}

///|
test "a map's own centers have exactly one nonzero coefficient in both orderings" {
  for level = 0; level <= 13; level = level + 1 {
    let g = Grid::from_level(level)
    let n = g.nside()
    for r in [1, n, 2 * n, 3 * n, g.ring_count()] {
      let ring = g.ring_info(r)
      for j in [0, ring.count() / 2, ring.count() - 1] {
        let pixel = ring.start() + j
        let point = g.ring_center(pixel)
        let nested = g.ring_to_nested(pixel)
        assert_eq(g.nested_center(nested), point)
        for (order, expected) in [(Ring, pixel), (Nested, nested)] {
          let (indices, weights) = g.bilinear_interpolation_weights(
            point, order,
          )
          assert_eq(indices[0], expected)
          assert_eq(weights, [1.0, 0.0, 0.0, 0.0])
        }
      }
    }
  }
}

///|
test "a dark pixel at its own center receives no light from bright neighbors" {
  for (n, pixel) in [(2, 25), (32, 0), (32, 12287)] {
    let g = Grid::new(n)
    let point = g.ring_center(pixel)
    let map = ScalarMap::filled(g, Ring, Some(1.0e16), g.npix()).with_value(
      pixel,
      Some(0.0),
    )
    assert_eq(map.interpolate_bilinear(point), Some(0.0))
    assert_eq(map.reorder(Nested).interpolate_bilinear(point), Some(0.0))
  }
}

///|
// Slot order is incidental; check the coefficient of the physical pixel.
fn boundary_weight(
  pixels : Array[Int32],
  weights : Array[Double],
  pixel : Int32,
) -> Double {
  for i = 0; i < 4; i = i + 1 {
    if pixels[i] == pixel {
      return weights[i]
    }
  }
  0.0
}

///|
test "equator vertex: tiny displacements select the right four pixels and propagate missingness" {
  let g = Grid::new(2)
  let blank = ScalarMap::filled(g, Ring, Some(0.0), 48)
  // RING 20 and 27 straddle zero. The next ring has sin(lat) = +/-1/3
  // and its first two centers are at 0 and pi/4.
  for (lat, near, far) in [(-5.0e-17, 28, 12), (5.0e-17, 12, 28)] {
    let p = LonLat::new(1.0e-17, lat)
    let y = lat.abs() / @math.asin(1.0 / 3.0)
    let x = 1.0e-17 / (@math.PI / 4.0)
    for order in [Ring, Nested] {
      let (pixels, weights) = g.bilinear_interpolation_weights(p, order)
      for (id, expected) in [(20, 0.5), (27, 0.5), (near, y), (near + 1, x * y)] {
        let actual = boundary_weight(
          pixels,
          weights,
          g.convert(id, Ring, order),
        )
        assert_true(
          (actual / expected - 1.0).abs() < 2.0e-15,
          msg="pixel=\{id}, weight=\{actual}, expected=\{expected}",
        )
      }
      let map = blank.reorder(order)
      let active = g.convert(near, Ring, order)
      let inactive = g.convert(far, Ring, order)
      assert_eq(map.with_value(active, None).interpolate_bilinear(p), None)
      assert_eq(
        map.with_value(inactive, None).interpolate_bilinear(p),
        Some(0.0),
      )
      let value = map
        .with_value(active, Some(1.0e16))
        .interpolate_bilinear(p)
        .unwrap()
      assert_true((value - 1.4712939827611636).abs() < 1.0e-15)
    }
  }
}

///|
test "both sides of zero retain even the smallest representable latitude" {
  let g = Grid::new(2)
  for d in [1L.reinterpret_as_double(), 1.0e-18] {
    for (lat, pixel) in [(-d, 28), (d, 12)] {
      let (pixels, weights) = g.bilinear_interpolation_weights(
        LonLat::new(0.0, lat),
        Ring,
      )
      assert_eq(
        boundary_weight(pixels, weights, pixel),
        d / @math.asin(1.0 / 3.0),
      )
    }
  }
}

///|
test "splitting a smallest latitude displacement does not double round the two corners" {
  let tiny = 1L.reinterpret_as_double()
  // Half the reciprocal ring spacing is 0.685... at nside 1 and 1.471...
  // at nside 2. Each corner therefore rounds to exactly one subnormal unit.
  for
    (n, lon, north, south, offset) in [
      (1, 0.0, 0, 8, 3),
      (2, @math.PI / 8.0, 12, 28, 1),
    ] {
    let g = Grid::new(n)
    for (lat, start) in [(tiny, north), (-tiny, south)] {
      let (pixels, weights) = g.bilinear_interpolation_weights(
        LonLat::new(lon, lat),
        Ring,
      )
      for pixel in [start, start + offset] {
        assert_eq(boundary_weight(pixels, weights, pixel), tiny)
      }
    }
  }
}

///|
test "the mathematical +/-30 degree knots do not borrow light from any neighbor" {
  // sin(30 degrees) = 1/2. These rings are unshifted at nside 4 and
  // shifted by half a pixel at nside 8.
  for (n, north, south, lon) in [(4, 40, 136, 0.0), (8, 176, 560, 5.625)] {
    let g = Grid::new(n)
    let bright = ScalarMap::filled(g, Ring, Some(1.0e16), g.npix())
    for (pixel, lat) in [(north, 30.0), (south, -30.0)] {
      let dark = bright.with_value(pixel, Some(0.0))
      for order in [Ring, Nested] {
        let map = dark.reorder(order)
        for p in [LonLat::degrees(lon, lat), g.ring_center(pixel)] {
          let (pixels, weights) = g.bilinear_interpolation_weights(p, order)
          assert_eq(
            boundary_weight(pixels, weights, g.convert(pixel, Ring, order)),
            1.0,
          )
          assert_eq(map.interpolate_bilinear(p), Some(0.0))
        }
      }
    }
  }
}

///|
test "one degree ulp either side of +/-30 reaches both pixels on the correct adjacent ring" {
  let g = Grid::new(4)
  for (sign, pixel) in [(1.0, 40), (-1.0, 136)] {
    for step in [-1L, 1L] {
      let lat = sign *
        (30.0.reinterpret_as_int64() + step).reinterpret_as_double()
      let start = if lat > sign * 30.0 { pixel - 16 } else { pixel + 16 }
      let (pixels, weights) = g.bilinear_interpolation_weights(
        LonLat::degrees(0.0, lat),
        Ring,
      )
      let z = if step > 0L { 2.0 / 3.0 } else { 1.0 / 3.0 }
      let fraction = (lat.abs() - 30.0).abs() /
        (@math.asin(z) * 180.0 / @math.PI - 30.0).abs()
      for id in [start, start + 15] {
        let weight = boundary_weight(pixels, weights, id)
        assert_true((weight / (0.5 * fraction) - 1.0).abs() < 2.0e-15)
      }
    }
  }
}

///|
test "signed longitude displacements are not rounded onto a meridian" {
  let g = Grid::new(4)
  for (lon, pixel) in [(1.0e-17, 41), (-1.0e-17, 55)] {
    let (pixels, weights) = g.bilinear_interpolation_weights(
      LonLat::degrees(lon, 30.0),
      Ring,
    )
    assert_eq(boundary_weight(pixels, weights, pixel), lon.abs() / 22.5)
  }
  for step in [-1L, 1L] {
    let lon = -(22.5.reinterpret_as_int64() + step).reinterpret_as_double()
    let pixel = if step > 0L { 54 } else { 40 }
    let (pixels, weights) = g.bilinear_interpolation_weights(
      LonLat::degrees(lon, 30.0),
      Ring,
    )
    assert_eq(
      boundary_weight(pixels, weights, pixel),
      (lon + 22.5).abs() / 22.5,
    )
  }
}

///|
test "one radian ulp off a polar ring preserves both sides including the polar mean" {
  for n in [4, 8192] {
    let g = Grid::new(n)
    for r in [1, 2, n - 1, 3 * n + 1, 4 * n - 2, 4 * n - 1] {
      let ring = g.ring_info(r)
      let center = ring.latitude()
      for step in [-1L, 1L] {
        let lat = (center.reinterpret_as_int64() + step).reinterpret_as_double()
        let (pixels, weights) = g.bilinear_interpolation_weights(
          LonLat::new(0.0, lat),
          Ring,
        )
        let adjacent = r + (if lat > center { -1 } else { 1 })
        if adjacent == 0 || adjacent == 4 * n {
          let quarter = (lat - center).abs() /
            (@math.PI / 2.0 - center.abs()) /
            4.0
          for id in [ring.start() + 1, ring.start() + 2] {
            assert_eq(boundary_weight(pixels, weights, id), quarter)
          }
        } else {
          let other = g.ring_info(adjacent)
          let fraction = (lat - center).abs() /
            (other.latitude() - center).abs()
          for id in [other.start(), other.start() + other.count() - 1] {
            let weight = boundary_weight(pixels, weights, id)
            assert_true(
              (weight / (fraction * 0.5) - 1.0).abs() < 2.0e-15,
              msg="n=\{n}, r=\{r}, step=\{step}, id=\{id}, weight=\{weight}",
            )
          }
        }
      }
    }
  }
}

///|
test "radian weights use the supplied western displacement before wrapping" {
  let g = Grid::new(4)
  let ring = g.ring_info(5)
  for x in [1.0e-17, 1.0e-14, 0.001] {
    let (p, w) = g.bilinear_interpolation_weights(
      LonLat::new(-x, ring.latitude()),
      Ring,
    )
    assert_eq(boundary_weight(p, w, 55), x / (@math.PI / 8.0))
  }
}

///|
test "equal longitude inputs cancel opposite RING samples exactly" {
  let g = Grid::new(2)
  let p = LonLat::degrees(225.0, 0.0)
  let q = LonLat::new(p.longitude(), p.latitude())
  assert_eq(p, q)
  let map = ScalarMap::filled(g, Ring, Some(0.0), g.npix())
    .with_value(24, Some(1.0e16))
    .with_value(25, Some(-1.0e16))
  for order in [Ring, Nested] {
    let layer = map.reorder(order)
    assert_eq(layer.interpolate_bilinear(p), Some(0.0))
    assert_eq(layer.interpolate_bilinear(q), Some(0.0))
    // Neither adjacent binary64 longitude is another midpoint.
    for step in [-1L, 1L] {
      let d = (225.0.reinterpret_as_int64() + step).reinterpret_as_double()
      let r = (q.longitude().reinterpret_as_int64() + step).reinterpret_as_double()
      for pt in [LonLat::degrees(d, 0.0), LonLat::new(r, 0.0)] {
        let value = layer.interpolate_bilinear(pt).unwrap()
        assert_true(if step < 0L { value > 0.0 } else { value < 0.0 })
      }
    }
    let (pixels, weights) = g.bilinear_interpolation_weights(q, order)
    for id in [24, 25] {
      assert_eq(
        boundary_weight(pixels, weights, g.convert(id, Ring, order)),
        0.5,
      )
    }
  }
}

///|
test "equal degree and radian inputs give identical ordered bilinear stencils" {
  for level = 0; level <= 13; level = level + 1 {
    let g = Grid::from_level(level)
    for lon in [0.0, 17.125, 225.0, -23.75, 359.99, 711.123456789, -1.0e-9] {
      for lat in [0.0, 30.0, -37.25, 12.345678901, -89.99, 89.999999999, 90.0] {
        let p = LonLat::degrees(lon, lat)
        let q = LonLat::new(p.longitude(), p.latitude())
        assert_eq(p, q)
        for order in [Ring, Nested] {
          let (ids, weights) = g.bilinear_interpolation_weights(p, order)
          let (other, actual) = g.bilinear_interpolation_weights(q, order)
          // Strict missing propagation observes even the zero-weight slots.
          assert_eq(other, ids)
          assert_eq(actual, weights)
        }
      }
    }
  }
}

///|
test "equivalent western phases use the published polar knot and the same missing slots" {
  let g = Grid::new(8)
  let ring = g.ring_info(7)
  let id = ring.start() + 20
  // Rounding the negative rational directly differs from subtracting a
  // turn from the published positive longitude by one bit.
  let lon = g.ring_center(id).longitude_degrees()
  let p = LonLat::degrees(lon, 48.0)
  let q = LonLat::degrees(lon - 360.0, 48.0)
  assert_eq(p, q)
  let (pixels, weights) = g.bilinear_interpolation_weights(p, Ring)
  let (other, actual) = g.bilinear_interpolation_weights(q, Ring)
  assert_eq(other, pixels)
  assert_eq(actual, weights)
  let (_, center) = g.bilinear_interpolation_weights(g.ring_center(id), Ring)
  assert_eq(center, [1.0, 0.0, 0.0, 0.0])
  let map = ScalarMap::filled(g, Ring, Some(1.0), g.npix())
  for pixel in pixels {
    let missing = map.with_value(pixel, None)
    assert_eq(missing.interpolate_bilinear(p), None)
    assert_eq(missing.interpolate_bilinear(q), None)
  }
}

///|
test "one ulp on either side of a western knot stays in its original unit" {
  let g = Grid::new(2)
  let center = g.ring_center(25)
  let lon = center.longitude_degrees()
  let rad = center.longitude()
  for step in [-1L, 1L] {
    let d = (lon.reinterpret_as_int64() + step).reinterpret_as_double()
    let r = (rad.reinterpret_as_int64() + step).reinterpret_as_double()
    let p = LonLat::degrees(d, 0.0)
    if step > 0L {
      // The next degree value still projects to exactly the same radian.
      assert_eq(p.longitude(), rad)
    }
    let neighbor = if step < 0L { 24 } else { 26 }
    for
      (point, fraction) in [
        (p, (d - lon).abs() / 45.0),
        (LonLat::new(r, 0.0), (r - rad).abs() / (@math.PI / 4.0)),
      ] {
      assert_true(point != center)
      let (ids, w) = g.bilinear_interpolation_weights(point, Ring)
      let value = boundary_weight(ids, w, neighbor)
      assert_true((value / fraction - 1.0).abs() < 2.0e-15)
    }
  }
}

///|
test "a signed approach to zero does not unbalance a polar ring across the seam" {
  let g = Grid::new(8)
  let ring = g.ring_info(7)
  let lat = g.ring_center(ring.start()).latitude_degrees()
  // +/-45/7 degrees straddle the seam. The displacement is too small
  // to change either distance, unlike rounding just the western knot.
  for x in [-1.0e-17, 0.0, 1.0e-17] {
    let (ids, w) = g.bilinear_interpolation_weights(
      LonLat::degrees(x, lat),
      Ring,
    )
    for id in [ring.start(), ring.start() + ring.count() - 1] {
      assert_eq(boundary_weight(ids, w, id), 0.5)
    }
  }
}

///|
test "a published latitude denotes the same ring at all interpolation levels" {
  let g = Grid::new(4)
  for id in [0, 1, 188, 189] {
    let p = g.ring_center(id)
    let d = LonLat::degrees(p.longitude_degrees(), p.latitude_degrees())
    let bounds = LonLatBox::new(p.longitude(), 1.0, p.latitude(), p.latitude())
    assert_true(bounds.contains(d))
    for level in 0..<14 {
      let h = Grid::from_level(level)
      assert_eq(
        h.bilinear_interpolation_weights(p, Ring),
        h.bilinear_interpolation_weights(d, Ring),
      )
    }
  }
}

///|
test "the same missing child masks every copy of a polar parent center" {
  let g = Grid::new(8)
  let p = Grid::new(4).ring_center(189)
  let map = ScalarMap::filled(g, Ring, Some(1.0), g.npix()).with_value(
    748,
    None,
  )
  let d = LonLat::degrees(p.longitude_degrees(), p.latitude_degrees())
  assert_eq(map.interpolate_bilinear(p), None)
  assert_eq(map.interpolate_bilinear(d), None)
}

///|
test "a reversible raw meridian uses the same four mask slots across a turn" {
  let x = 0.01687378866674205
  for n in [8, 1024, 8192] {
    let g = Grid::new(n)
    for y in [0.0, 1.0e-18, -0.97] {
      let p = LonLat::new(x, y)
      let q = LonLat::new(x - 2.0 * @math.PI, y)
      assert_eq(p.separation(q), 0.0)
      for order in [Ring, Nested] {
        assert_eq(
          g.bilinear_interpolation_weights(p, order),
          g.bilinear_interpolation_weights(q, order),
        )
      }
    }
  }
}

///|
test "a signed inverse beside a polar knot keeps its nonzero neighbour" {
  let g = Grid::new(8)
  let x = -6.42857142857143
  let a = LonLat::degrees(x, 45.0)
  let b = LonLat::new(x * (3.141592653589793 / 180.0), 3.141592653589793 / 4.0)
  assert_eq(a.separation(b), 0.0)
  let map = ScalarMap::filled(g, Ring, Some(1.0), g.npix())
  for order in [Ring, Nested] {
    assert_eq(
      g.bilinear_interpolation_weights(a, order),
      g.bilinear_interpolation_weights(b, order),
    )
    for id in [84, 110] {
      for value in [None, Some(1.0e16)] {
        let image = map.with_value(id, value).reorder(order)
        assert_eq(image.interpolate_bilinear(a), image.interpolate_bilinear(b))
      }
    }
  }
}

///|
test "the same latitude between fine polar rings uses a single row fraction" {
  let g = Grid::new(8192)
  for sign in [-1.0, 1.0] {
    let a = LonLat::degrees(0.0, sign * 78.48218247905945)
    let b = LonLat::new(0.0, a.latitude())
    assert_eq(a.separation(b), 0.0)
    for order in [Ring, Nested] {
      assert_eq(
        g.bilinear_interpolation_weights(a, order),
        g.bilinear_interpolation_weights(b, order),
      )
    }
  }
}

///|
test "polar ring midpoint cancels equal and opposite data without snapping neighbours" {
  let g = Grid::new(32)
  let y = g.ring_center(846).latitude_degrees()
  let p = LonLat::degrees(30.0, y)
  let q = LonLat::new(p.longitude(), p.latitude())
  let m = ScalarMap::filled(g, Ring, Some(0.0), g.npix())
    .with_value(846, Some(1.0e16))
    .with_value(847, Some(-1.0e16))
  for order in [Ring, Nested] {
    let layer = m.reorder(order)
    for pt in [p, q] {
      let (ids, w) = g.bilinear_interpolation_weights(pt, order)
      for i, id in ids {
        let k = g.convert(id, order, Ring)
        assert_eq(w[i], if k == 846 || k == 847 { 0.5 } else { 0.0 })
      }
      assert_eq(layer.interpolate_bilinear(pt), Some(0.0))
    }
    for step in [-1L, 1L] {
      let x = (30.0.reinterpret_as_int64() + step).reinterpret_as_double()
      let r = (q.longitude().reinterpret_as_int64() + step).reinterpret_as_double()
      for pt in [LonLat::degrees(x, y), LonLat::new(r, q.latitude())] {
        let value = layer.interpolate_bilinear(pt).unwrap()
        assert_true(if step < 0L { value > 0.0 } else { value < 0.0 })
      }
    }
  }
}
