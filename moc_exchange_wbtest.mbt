///|
test "STMOC compact repeated visits round trip below, at and above the old limit" {
  let l = MocLimits::default()
  for n in [25000, 25001, 30000, 49999] {
    let src = StringBuilder()
    src.write_string("t61/")
    for i = 0; i < n; i = i + 1 {
      src.write_string((2 * i).to_string())
      src.write_string(" ")
    }
    src.write_string("s29/1 3")
    let text = src.to_string()
    let visits = Moc2::from_ascii(text, l)
    let bytes = visits.to_fits(l)
    let ascii = visits.to_ascii(l)
    let json = visits.to_json(l)
    let fit = Moc2::from_fits(bytes, l)
    assert_eq(ascii, text)
    // Two words per disjoint time, then exactly two sky ranges for the group.
    assert_eq(bytes.length(), 5760 + ((n + 2) * 16 + 2879) / 2880 * 2880)
    for result in [fit, Moc2::from_ascii(ascii, l), Moc2::from_json(json, l)] {
      assert_true(result.equals(visits))
      let tick = (2 * n - 2).to_int64()
      assert_true(result.contains(Some(1L), Some(0L)))
      assert_false(result.contains(Some(3L), Some(tick - 1L)))
      assert_true(result.contains(Some(3L), Some(tick)))
      assert_false(result.contains(Some(2L), Some(tick)))
      assert_false(result.contains(Some(1L), Some(tick + 1L)))
    }
  }
}

///|
test "STMOC canonical nonempty axes preserve both ranks without empty pairs" {
  let l = MocLimits::default()
  for
    (input, expected) in [
      ("t61/1 s29/2 t61/ s29/", "t61/1 s29/2"),
      ("t60/1 s27/2 t61/ s29/", "t60/1 61/ s27/2 29/"),
      ("t61/0-1 s29/0-3", "t60/0 61/ s28/0 29/"),
      ("t61/1 s29/2 t61/3 s29/2-3", "t61/1 s29/2 t61/3 s29/2-3"),
      (
        "t61/1 s29/2 t61/3 s29/1 t61/5 s29/2", "t61/1 s29/2 t61/3 s29/1 t61/5 s29/2",
      ),
      ("t61/ s29/", "t61/ s29/"),
    ] {
    let m = Moc2::from_ascii(input, l)
    assert_eq(m.to_ascii(l), expected)
    assert_true(Moc2::from_ascii(expected, l).equals(m))
    assert_true(Moc2::from_json(m.to_json(l), l).equals(m))
  }
}

///|
test "shared interval budgets count candidates and only additional associations" {
  let l = MocLimits::default()
  let exact = MocLimits::new(7, 5, 500)
  let short = MocLimits::new(6, 5, 500)
  let src = "t61/0 2 4 s29/1 3"
  let m = Moc2::from_ascii(src, l)
  let json = m.to_json(l)
  let fits = m.to_fits(l)
  assert_true(Moc2::from_ascii(src, exact).equals(m))
  assert_true(Moc2::from_json(json, exact).equals(m))
  assert_true(Moc2::from_fits(fits, exact).equals(m))
  for
    call in [
      () => Moc2::from_ascii(src, short) |> ignore,
      () => Moc2::from_json(json, short) |> ignore,
      () => Moc2::from_fits(fits, short) |> ignore,
      () => m.to_ascii(short) |> ignore,
      () => m.to_json(short) |> ignore,
      () => m.to_fits(short) |> ignore,
    ] {
    moc_expect_error(ResourceLimit, call)
  }
  assert_eq(m.to_ascii(exact), src)
  assert_eq(m.to_json(exact), json)
  assert_eq(m.to_fits(exact), fits)
}

///|
test "canonical spatial and temporal output must fit the matching input limits" {
  let l = MocLimits::default()
  let one = MocLimits::new(1, 30, 500)
  let map = Moc::from_ascii("13/0-4", one)
  let space = map.to_moc2()
  let time = Moc2::from_ascii("t61/0-2", one)
  moc_expect_error(ResourceLimit, () => map.to_ascii(one) |> ignore)
  moc_expect_error(ResourceLimit, () => map.to_json(one) |> ignore)
  moc_expect_error(ResourceLimit, () => map.uniq(one) |> ignore)
  moc_expect_error(ResourceLimit, () => space.to_fits(one, nuniq=true) |> ignore)
  for m in [space, time] {
    moc_expect_error(ResourceLimit, () => m.to_ascii(one) |> ignore)
    moc_expect_error(ResourceLimit, () => m.to_json(one) |> ignore)
    assert_true(Moc2::from_fits(m.to_fits(one), one).equals(m))
    assert_true(Moc2::from_ascii(m.to_ascii(l), l).equals(m))
  }
}

///|
test "FITS string values keep significant leading blanks but allow right padding" {
  let l = MocLimits::default()
  for
    (source, axis, value) in [
      ("29/4", "COORDSYS", "C"),
      ("t61/2", "TIMESYS", "TCB"),
    ] {
    let m = Moc2::from_ascii(source, l)
    let data = m.to_fits(l)
    let padded = moc2_card(
      data,
      13,
      axis,
      "'" + value + "       ' / coordinate frame",
    )
    assert_true(Moc2::from_fits(padded, l).equals(m))
    for
      (slot, key, text) in [
        (0, "XTENSION", "BINTABLE"),
        (8, "TFORM1", "1K"),
        (10, "MOCVERS", "2.0"),
        (12, "ORDERING", "RANGE"),
        (13, axis, value),
      ] {
      let bad = moc2_card(data, slot, key, "' " + text + "      '")
      moc_expect_error(InvalidData, () => Moc2::from_fits(bad, l) |> ignore)
    }
  }
}

///|
test "FITS keyword fields cannot shift structural cards or disguise column scaling" {
  let l = MocLimits::default()
  let data = Moc2::from_ascii("29/4", l).to_fits(l)
  for
    (slot, key, text) in [
      (-1, " BITPIX", "8"),
      (8, " TFORM1", "'1K'"),
      (15, "TS CAL1", "2"),
      (15, "tscal1", "2"),
    ] {
    let bad = moc2_card(data, slot, key, text)
    moc_expect_error(InvalidData, () => Moc2::from_fits(bad, l) |> ignore)
  }
}

///|
test "STMOC rejects a Cartesian association count larger than signed Int32" {
  let src = StringBuilder()
  for prefix in ["t61/", "s29/"] {
    src.write_string(prefix)
    for i = 0; i < 50000; i = i + 1 {
      src.write_string((2 * i).to_string())
      src.write_string(" ")
    }
  }
  moc_expect_error(ResourceLimit, () => {
    Moc2::from_ascii(src.to_string(), MocLimits::default()) |> ignore
  })
}
