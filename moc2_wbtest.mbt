///|
fn moc2_reject(f : () -> Moc2 raise HealpixError) -> Unit raise {
  let rejected = try {
    f() |> ignore
    false
  } catch {
    _ => true
  }
  assert_true(rejected)
}

///|
test "MOC 2.0 highest indices and every spatial and temporal depth" {
  let l = MocLimits::default()
  for time in [true, false] {
    for order = 0; order <= (if time { 61 } else { 29 }); order = order + 1 {
      let n = if time { 2L << order } else { 12L << (2 * order) }
      let text = (if time { "t" } else { "" }) + "\{order}/\{n-1L}"
      let m = Moc2::from_ascii(text, l)
      assert_eq(m.to_ascii(l), text)
      assert_true(Moc2::from_json(m.to_json(l), l).equals(m))
      assert_true(Moc2::from_fits(m.to_fits(l), l).equals(m))
      if !time {
        assert_true(Moc2::from_fits(m.to_fits(l, nuniq=true), l).equals(m))
      }
      moc2_reject(() => Moc2::from_ascii("\{order}/\{n}", l, temporal=time))
    }
  }
}

///|
test "MOC 2.0 unexpanded domains, compaction, promotion and empty metadata" {
  let l = MocLimits::default()
  let all = Moc2::from_ascii("29/0-3458764513820540927", l)
  assert_eq(all.to_ascii(l), "0/0-11 29/")
  assert_eq(
    Moc2::from_ascii("61/0-4611686018427387903", l, temporal=true).to_ascii(l),
    "t0/0-1 61/",
  )
  assert_eq(all.complement(l).to_ascii(l), "29/")
  let old = Moc::from_ascii("13/805306367", l)
  assert_true(old.to_moc2().contains(Some(3458764513820540927L), None))
  for
    text in [
      "29/", "t61/", "t61/ s29/", "t61/4611686018427387903 s29/3458764513820540927",
    ] {
    let m = Moc2::from_ascii(text, l)
    assert_true(Moc2::from_fits(m.to_fits(l), l).equals(m))
    assert_true(Moc2::from_json(m.to_json(l), l).equals(m))
    assert_true(m.complement(l).complement(l).equals(m))
  }
}

///|
test "IVOA 5.1 pairs retain correlations and use the FITS high bit" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/1 s29/0-2 t61/3 s28/0 t60/2 61/6 s29/2 5", l)
  for t = 0; t < 8; t = t + 1 {
    for s = 0; s < 8; s = s + 1 {
      let want = (t == 1 && s < 3) ||
        (t == 3 && s < 4) ||
        (t >= 4 && t <= 6 && (s == 2 || s == 5))
      assert_eq(m.contains(Some(s.to_int64()), Some(t.to_int64())), want)
    }
  }
  let f = m.to_fits(l)
  assert_eq(f[5760], 128)
  assert_eq(f[5767], 1)
  assert_eq(f[5775], 2)
  assert_eq(f[5783], 0)
  assert_eq(f[5791], 3)
  assert_true(Moc2::from_fits(f, l).equals(m))
  assert_true(Moc2::from_ascii(m.to_ascii(l), l).equals(m))
  assert_true(Moc2::from_json(m.to_json(l), l).equals(m))
}

///|
test "MOC 2.0 ASCII grouping and Appendix F alternatives" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/0 2 s29/1 t61/3 s29/1", l)
  let n = Moc2::from_json(
    "[{\"t\":{\"61\":[0]}},{\"s\":{\"29\":[1]}},{\"s\":{\"29\":[1]},\"t\":{\"60\":[1]}}]",
    l,
  )
  assert_true(n.equals(m))
  assert_true(
    n.equals(Moc2::from_ascii("t61/0 s29/1 t60/1 s29/1 t61/ s29/", l)),
  )
  assert_eq(n.to_ascii(l), "t60/1 61/0 s29/1")
  assert_eq(
    Moc2::from_json("{\"61\":[9007199254740993]}", l, temporal=true).to_ascii(l),
    "t61/9007199254740993",
  )
}

///|
test "MOC 2.0 observations at coarser resolution and exact surface sets" {
  let l = MocLimits::default()
  let a = Moc2::from_ascii("t61/0 s29/0 t61/1 s29/5", l)
  let b = Moc2::from_ascii("t60/0 s28/0-1", l)
  assert_true(a.intersection(b, l).equals(b))
  assert_true(a.intersection(b, l, surface=true).equals(a))
  assert_true(a.union(b, l).equals(b))
  assert_true(
    b
    .difference(a, l, surface=true)
    .union(a, l, surface=true)
    .equals(Moc2::from_ascii("t60/0 s28/0-1 t61/ s29/", l)),
  )
  assert_eq(b.difference(a, l).to_ascii(l), "t60/ s28/")
  let u = Moc2::from_ascii("29/1", l)
  let v = Moc2::from_ascii("28/0", l)
  assert_true(u.intersection(v, l).equals(v))
  assert_true(u.intersection(v, l, surface=true).equals(u))
  moc2_reject(() => u.union(a, l))
}

///|
test "MOC 2.0 malformed dimensions, overflows, overlaps and budgets" {
  let l = MocLimits::default()
  for
    s in [
      "", "30/0", "t62/0", "29/9223372036854775808", "29/1 0", "29/2-1", "0/0 29/1",
      "t61/0 s29/1 t61/0 s29/2", "t61/1 s29/", "s29/1 t61/2", "t61/1 s29/0 t61/2",
      "t61/s29/", "t61/-1", "s29/0\t1",
    ] {
    moc2_reject(() => Moc2::from_ascii(s, l))
  }
  for
    s in [
      "{\"29\":[01]}", "{\"29\":[3458764513820540928]}", "{\"t\":{\"61\":[1.0]}}",
      "{\"29\":[],\"29\":[]}", "[{\"t\":{}}]", "{\"s\":{},\"t\":{}}",
    ] {
    moc2_reject(() => Moc2::from_json(s, l))
  }
  let small = MocLimits::new(5, 1, 200)
  moc_expect_error(ResourceLimit, () => {
    Moc2::from_ascii("t61/0 2 4 s29/1 3", small) |> ignore
  })
  moc_expect_error(ResourceLimit, () => {
    Moc2::from_ascii("0/0-11", l).to_json(small) |> ignore
  })
}

///|
test "MOC 2.0 FITS rejects truncated or inconsistent tables" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/1 s29/3", l)
  let f = m.to_fits(l)
  for i in [0, 2880, 5760, 5768, 5792] {
    let data = f.to_array()
    data[i] = 1
    moc2_reject(() => Moc2::from_fits(Bytes::from_array(data), l))
  }
  moc2_reject(() => Moc2::from_fits(f[:5760].to_owned(), l))
  moc_expect_error(InvalidData, () => m.to_fits(l, nuniq=true) |> ignore)
  let data = Moc2::from_ascii("28/0", l).to_fits(l).to_array()
  data[5767] = 1
  moc2_reject(() => Moc2::from_fits(Bytes::from_array(data), l))
}

///|
test "STMOC set sweep agrees with point truth tables across gaps and overlaps" {
  let l = MocLimits::default()
  let a = Moc2::from_ascii("t61/0-2 s29/1 3 t61/4-7 s29/4-6", l)
  let b = Moc2::from_ascii("t61/1-4 s29/0-4 t61/6-8 s29/6", l)
  let join = a.union(b, l)
  let common = a.intersection(b, l)
  let minus = a.difference(b, l)
  let inverse = a.complement(l)
  for t = 0; t < 10; t = t + 1 {
    for p = 0; p < 9; p = p + 1 {
      let x = (t < 3 && (p == 1 || p == 3)) ||
        (t >= 4 && t < 8 && p >= 4 && p <= 6)
      let y = (t >= 1 && t < 5 && p <= 4) || (t >= 6 && t <= 8 && p == 6)
      let sky = Some(p.to_int64())
      let tick = Some(t.to_int64())
      assert_eq(join.contains(sky, tick), x || y)
      assert_eq(common.contains(sky, tick), x && y)
      assert_eq(minus.contains(sky, tick), x && !y)
      assert_eq(inverse.contains(sky, tick), !x)
    }
  }
  for m in [join, common, minus, inverse] {
    assert_true(Moc2::from_fits(m.to_fits(l), l).equals(m))
    assert_true(Moc2::from_ascii(m.to_ascii(l), l).equals(m))
    assert_true(Moc2::from_json(m.to_json(l), l).equals(m))
  }
}

///|
test "coarsening preserves every footprint in a shared bin and charges work" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/0-4 s29/0 t61/5 s29/4 t61/6-9 s29/8", l)
  let empty = Moc2::from_ascii("t59/ s28/", l)
  let expected = Moc2::from_ascii("t59/0 s28/0 t59/1 s28/0-2 t59/2 s28/2", l)
  assert_true(m.union(empty, l).equals(expected))
  moc_expect_error(ResourceLimit, () => {
    m.union(empty, MocLimits::new(1, 1, 0)) |> ignore
  })
}

///|
test "joint resolution is selected before any observation is discarded" {
  let l = MocLimits::default()
  let a = Moc2::from_ascii("t61/0s29/0", l)
  let b = Moc2::from_ascii("t61/1 s29/3", l)
  let c = Moc2::from_ascii("t60/0 s28/0", l)
  assert_true(a.intersection_all([b, c], l).equals(c))
  assert_true(b.intersection_all([c, a], l).equals(c))
  assert_true(c.intersection_all([a, b], l).equals(c))
  assert_true(a.intersection_all([], l).equals(a))
  moc2_reject(() => a.intersection_all([Moc2::from_ascii("29/0", l)], l))
}

///|
test "FITS required card layout, string types and declared vs stored depth" {
  let l = MocLimits::default()
  let narrow = Moc2::from_ascii("0/1", l).to_fits(l, nuniq=true)
  for off in [80, 2880 + 3 * 80] {
    let data = narrow.to_array()
    for i = off; i < off + 80; i = i + 1 {
      let tmp = data[i]
      data[i] = data[i + 80]
      data[i + 80] = tmp
    }
    moc2_reject(() => Moc2::from_fits(Bytes::from_array(data), l))
  }
  let data = narrow.to_array()
  let misplaced = narrow.to_array()
  misplaced[8] = 32
  misplaced[9] = 61
  moc2_reject(() => Moc2::from_fits(Bytes::from_array(misplaced), l))
  let vers = 2880 + 10 * 80
  data[vers + 10] = 32
  data[vers + 19] = 32
  moc2_reject(() => Moc2::from_fits(Bytes::from_array(data), l))
  let deeper = narrow.to_array()
  let order = 2880 + 14 * 80
  deeper[order + 28] = 50
  deeper[order + 29] = 57
  assert_eq(
    Moc2::from_fits(Bytes::from_array(deeper), l).to_ascii(l),
    "0/1 29/",
  )
  deeper[5760] = 128
  moc2_reject(() => Moc2::from_fits(Bytes::from_array(deeper), l))
}

///|
/// Replace a card, or append at END. Slots are relative to the extension;
/// a negative slot selects the corresponding primary header card.
fn moc2_card(data : Bytes, slot : Int32, key : String, value : String) -> Bytes {
  let buf = data.to_array()
  let cards = []
  fits_card(cards, key, value)
  let offset = if slot < 0 { -80 * slot } else { 2880 + 80 * slot }
  if data[offset:offset + 8].to_owned() == b"END     " {
    fits_card(cards, "END", "")
  }
  for i, byte in cards {
    buf[offset + i] = byte
  }
  Bytes::from_array(buf)
}

///|
test "FITS decimal identity scaling preserves exact integer endpoints" {
  let l = MocLimits::default()
  for (text, uniq) in [("29/9007199254740993", false), ("12/555", true)] {
    let m = Moc2::from_ascii(text, l)
    let data = m.to_fits(l, nuniq=uniq)
    for value in ["1.0", "+01", "10.D-1", ".001E+3", "+1.0E0", "0001."] {
      let buf = moc2_card(data, 15, "TSCAL1", value)
      assert_true(Moc2::from_fits(buf, l).equals(m))
    }
    for value in ["0.0", "-0.E+3", "+.0D-3", "-0", "0E999999999999"] {
      let buf = moc2_card(data, 15, "TZERO1", value)
      assert_true(Moc2::from_fits(buf, l).equals(m))
    }
  }
}

///|
test "FITS non-identity and malformed scaling cannot round into acceptance" {
  let l = MocLimits::default()
  let data = Moc2::from_ascii("29/1", l).to_fits(l)
  for
    value in [
      "1.00000000000000001", "0.99999999999999999", "-1", "1E1", "1E-1", "0", "1E+",
      "1.0.0", "1e0", "1 D0", "1D9999999999999", "'1'",
    ] {
    moc2_reject(() => Moc2::from_fits(moc2_card(data, 15, "TSCAL1", value), l))
  }
  for value in ["1E-400", "0.01", "-1", ".", "E0", "0D-", "00..", "NaN", ""] {
    moc2_reject(() => Moc2::from_fits(moc2_card(data, 15, "TZERO1", value), l))
  }
}

///|
test "FITS integer header values and scalar column repeat counts" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("12/555", l)
  let data = m.to_fits(l)
  for value in ["+8", "08", "-032", "+0064"] {
    assert_true(
      Moc2::from_fits(moc2_card(data, -1, "BITPIX", value), l).equals(m),
    )
  }
  for value in ["-8", "-16", "65", "8.", "--32", "+-8"] {
    moc2_reject(() => Moc2::from_fits(moc2_card(data, -1, "BITPIX", value), l))
  }
  for (uniq, value) in [(false, "'01K'"), (true, "'001J'"), (true, "'J'")] {
    let buf = moc2_card(m.to_fits(l, nuniq=uniq), 8, "TFORM1", value)
    assert_true(Moc2::from_fits(buf, l).equals(m))
  }
  for value in ["'0K'", "'02K'", "'01'", "'1D'", "'1 K'", "''"] {
    moc2_reject(() => Moc2::from_fits(moc2_card(data, 8, "TFORM1", value), l))
  }
}

///|
test "FITS TDIM1 cannot turn undefined fill into RANGE endpoints" {
  let l = MocLimits::default()
  let raw = Moc2::from_ascii("29/4", l).to_fits(l)
  let a = moc2_card(raw, 15, "TDIM1", "'(0)     '")
  let b = a.to_array()
  // Change only the unused words, from [4, 5) to [7, 8).
  b[5767] = 7
  b[5775] = 8
  for data in [a, Bytes::from_array(b)] {
    moc_expect_error(InvalidData, () => Moc2::from_fits(data, l) |> ignore)
  }
}

///|
test "FITS TDIM1 accepts any singleton shape for scalar J and K columns" {
  let l = MocLimits::default()
  for
    (text, uniq, slot) in [
      ("29/4", false, 15),
      ("12/555", true, 15),
      ("29/9007199254740993", true, 15),
      ("t61/11", false, 15),
      ("t61/1 s29/4", false, 17),
      ("29/", false, 15),
    ] {
    let m = Moc2::from_ascii(text, l)
    let raw = m.to_fits(l, nuniq=uniq)
    for shape in ["'(1)     '", "'(1,1)'", "'( 01 , 1, 001 ) ' / one element"] {
      let data = moc2_card(raw, slot, "TDIM1", shape)
      assert_true(Moc2::from_fits(data, l).equals(m))
    }
  }
}

///|
test "FITS TDIM1 must describe exactly one element even in an empty table" {
  let l = MocLimits::default()
  for
    (text, uniq, slot) in [
      ("12/555", true, 15),
      ("29/4", false, 15),
      ("t61/11", false, 15),
      ("t61/1 s29/4", false, 17),
      ("29/", false, 15),
    ] {
    let raw = Moc2::from_ascii(text, l).to_fits(l, nuniq=uniq)
    for shape in ["'(0)'", "'(1,0)'", "'(2)'", "'(1,2)'", "'(4294967297,1)'"] {
      let data = moc2_card(raw, slot, "TDIM1", shape)
      moc_expect_error(InvalidData, () => Moc2::from_fits(data, l) |> ignore)
    }
  }
}

///|
test "FITS TDIM1 requires one well-formed string card" {
  let l = MocLimits::default()
  let raw = Moc2::from_ascii("29/4", l).to_fits(l)
  for
    shape in [
      "1", "(1)", "''", "'1'", "'()'", "'(1'", "'(1,)'", "'(,1)'", "'(1,,1)'", "'(1 1)'",
      "'(1.0)'", "'(-1)'", "'(1)x'", "'(1)' x",
    ] {
    let data = moc2_card(raw, 15, "TDIM1", shape)
    moc_expect_error(InvalidData, () => Moc2::from_fits(data, l) |> ignore)
  }
  let once = moc2_card(raw, 15, "TDIM1", "'(1)'")
  let twice = moc2_card(once, 16, "TDIM1", "'(1)'")
  moc_expect_error(InvalidData, () => Moc2::from_fits(twice, l) |> ignore)
}

///|
test "FITS null primary has neither indexed axes nor table counts" {
  let l = MocLimits::default()
  let raw = Moc2::from_ascii("29/4", l).to_fits(l)
  for
    key in [
      "NAXIS1", "NAXIS2", "NAXIS3", "NAXIS999", "PCOUNT", "GCOUNT", "TFIELDS",
    ] {
    let data = moc2_card(raw, -4, key, "7")
    moc_expect_error(InvalidData, () => Moc2::from_fits(data, l) |> ignore)
  }
}

///|
test "FITS BINTABLE has only axes 1 and 2 and no heap" {
  let l = MocLimits::default()
  let raw = Moc2::from_ascii("29/4", l).to_fits(l)
  for
    (key, value) in [
      ("NAXIS3", "2"),
      ("NAXIS0", "2"),
      ("NAXIS01", "8"),
      ("NAXIS999", "2"),
      ("THEAP", "16"),
    ] {
    let data = moc2_card(raw, 15, key, value)
    moc_expect_error(InvalidData, () => Moc2::from_fits(data, l) |> ignore)
  }
}

///|
test "FITS column descriptors must name the single declared field" {
  let l = MocLimits::default()
  let raw = Moc2::from_ascii("29/4", l).to_fits(l)
  for
    (key, value) in [
      ("TFORM2", "'1K      '"),
      ("TFORM0", "'1K'"),
      ("TFORM01", "'1K'"),
      ("TFORM999", "'1K'"),
      ("TDIM2", "'(1)'"),
      ("TDIM01", "'(0)'"),
      ("TSCAL01", "2"),
      ("TSCAL2", "1"),
      ("TZERO2", "0"),
      ("TNULL2", "0"),
      ("TTYPE2", "'INDEX'"),
      ("TUNIT2", "'s'"),
      ("TDISP2", "'I20'"),
    ] {
    let data = moc2_card(raw, 15, key, value)
    moc_expect_error(InvalidData, () => Moc2::from_fits(data, l) |> ignore)
  }
}

///|
test "FITS structural counts must agree with the two scalar RANGE rows" {
  let l = MocLimits::default()
  let raw = Moc2::from_ascii("29/4", l).to_fits(l)
  for
    (slot, key, count) in [
      (-2, "NAXIS", 0),
      (2, "NAXIS", 2),
      (3, "NAXIS1", 8),
      (4, "NAXIS2", 2),
      (5, "PCOUNT", 0),
      (6, "GCOUNT", 1),
      (7, "TFIELDS", 1),
    ] {
    for n in [count - 1, count + 1] {
      let data = moc2_card(raw, slot, key, n.to_string())
      moc_expect_error(InvalidData, () => Moc2::from_fits(data, l) |> ignore)
    }
  }
}

///|
test "FITS legal count spellings, first-column descriptors and unrelated metadata survive" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("29/4", l)
  let mut data = m.to_fits(l)
  for
    (slot, key, value) in [
      (-2, "NAXIS", "+00"),
      (2, "NAXIS", "02"),
      (3, "NAXIS1", "+008"),
      (4, "NAXIS2", "02"),
      (5, "PCOUNT", "00"),
      (6, "GCOUNT", "+1"),
      (7, "TFIELDS", "01"),
      (8, "TFORM1", "'01K'"),
      (15, "TDIM1", "'(1,1)'"),
      (16, "TUNIT1", "'ct      '"),
      (17, "TDISP1", "'I20'"),
      (18, "NAXIS3A", "2"),
      (19, "TFORMAT", "'custom'"),
      (20, "TDIMSYS", "'custom'"),
      (21, "ORIGIN2", "'other'"),
    ] {
    data = moc2_card(data, slot, key, value)
  }
  assert_true(Moc2::from_fits(data, l).equals(m))
}

///|
test "STMOC orders time before space, including a footprint that recurs after a gap" {
  let l = MocLimits::default()
  // IVOA MOC 2.0 section 5 requires increasing temporal order. The
  // repeated footprint must not move time 5 ahead of the slice at 3.
  moc2_reject(() => Moc2::from_ascii("t61/1 5 s29/1 t61/3 s29/2", l))
  let m = Moc2::from_ascii("t61/1 s29/1 t61/3 s29/2 t61/5 s29/1", l)
  for
    n in [
      Moc2::from_ascii(m.to_ascii(l), l),
      Moc2::from_json(m.to_json(l), l),
      Moc2::from_fits(m.to_fits(l), l),
    ] {
    assert_true(n.equals(m))
    for t in 0..<7 {
      assert_eq(n.contains(Some(1L), Some(t.to_int64())), t == 1 || t == 5)
      assert_eq(n.contains(Some(2L), Some(t.to_int64())), t == 3)
    }
  }
}

///|
test "FITS explicit celestial frames must agree with the spatial axis" {
  let l = MocLimits::default()
  for
    (text, uniq, slot) in [
      ("12/1", true, 15),
      ("29/1", false, 15),
      ("t61/2 s29/1", false, 17),
    ] {
    let m = Moc2::from_ascii(text, l)
    let raw = m.to_fits(l, nuniq=uniq)
    for key in ["RADESYS", "RADECSYS", "RADE1"] {
      let ok = moc2_card(raw, slot, key, "'ICRS    ' / sky")
      assert_true(Moc2::from_fits(ok, l).equals(m))
      for v in ["'FK4'", "'FK5'", "'GAPPT'", "ICRS", "' ICRS'", "''"] {
        moc2_reject(() => Moc2::from_fits(moc2_card(raw, slot, key, v), l))
      }
      moc2_reject(() => {
        Moc2::from_fits(moc2_card(ok, slot + 1, key, "'ICRS'"), l)
      })
    }
  }
}

///|
test "FITS time coordinates cannot silently switch reference positions" {
  let l = MocLimits::default()
  for (text, slot) in [("t61/212000000000000001", 15), ("t61/2 s29/1", 17)] {
    let m = Moc2::from_ascii(text, l)
    let raw = m.to_fits(l)
    for key in ["TREFPOS", "TRPOS1"] {
      let ok = moc2_card(raw, slot, key, "'BARYCENTER' / origin")
      assert_true(Moc2::from_fits(ok, l).equals(m))
      for
        v in [
          "'TOPOCENTER'", "'GEOCENTER'", "'HELIOCENTER'", "'UNKNOWN'", "BARYCENTER",
        ] {
        moc2_reject(() => Moc2::from_fits(moc2_card(raw, slot, key, v), l))
      }
      moc2_reject(() => {
        Moc2::from_fits(moc2_card(ok, slot + 1, key, "'BARYCENTER'"), l)
      })
    }
  }
}

///|
test "FITS reference cards are scoped to the MOC axes and HDU" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/2 s29/1", l)
  let raw = m.to_fits(l)
  let header = moc2_card(
    moc2_card(raw, 17, "RADESYS", "'ICRS'"),
    18,
    "TREFPOS",
    "'BARYCENTER'",
  )
  assert_true(Moc2::from_fits(header, l).equals(m))
  moc2_reject(() => {
    Moc2::from_fits(moc2_card(header, 19, "TRPOS1", "'TOPOCENTER'"), l)
  })
  moc2_reject(() => Moc2::from_fits(moc2_card(header, 19, "RADE1", "'FK5'"), l))
  assert_true(
    Moc2::from_fits(moc2_card(header, -4, "RADESYS", "'FK5'"), l).equals(m),
  )
  let space = Moc2::from_ascii("29/1", l)
  assert_true(
    Moc2::from_fits(
      moc2_card(space.to_fits(l), 15, "TREFPOS", "'GEOCENTER'"),
      l,
    ).equals(space),
  )
}

///|
test "raw JSON preserves adjacent TCB ticks above binary64 precision" {
  let l = MocLimits::default()
  for text in ["t61/212000000000000001", "t61/212000000000000001 s29/1"] {
    let m = Moc2::from_ascii(text, l)
    let copy = Moc2::from_json(m.to_json(l), l)
    assert_true(copy.equals(m))
    let space = if m.paired() { Some(1L) } else { None }
    assert_true(copy.contains(space, Some(212000000000000001L)))
    assert_false(copy.contains(space, Some(212000000000000000L)))
  }
}

///|
fn moc2_time_frame(data : Bytes, slot : Int32) -> Bytes {
  moc2_card(
    moc2_card(data, slot, "JDREF", "0"),
    slot + 1,
    "TREFPOS",
    "'BARYCENTER'",
  )
}

///|
test "MOC time range cannot relabel its TCB epoch or units" {
  let l = MocLimits::default()
  for
    (text, slot) in [("t61/86400000000-172799999999", 15), ("t61/1 s29/2", 17)] {
    let m = Moc2::from_ascii(text, l)
    let raw = m.to_fits(l)
    let clock = moc2_card(
      moc2_card(raw, slot, "TCTYP1", "'TIME'"),
      slot + 1,
      "TUNIT1",
      "'us'",
    )
    let ready = moc2_time_frame(clock, slot + 2)
    assert_true(Moc2::from_fits(ready, l).equals(m))
    for
      (key, value) in [
        ("JDREF", "2451545"),
        ("JDREF", "1D-500"),
        ("MJDREF", "0"),
        ("DATEREF", "'2000-01-01'"),
        ("TIMEOFFS", "-1"),
        ("TIMEZERO", "1"),
        ("TCUNI1", "'s'"),
        ("TCRVL1", "1"),
        ("TCRPX1", "2"),
        ("TCDLT1", "0.5"),
      ] {
      moc2_reject(() => {
        Moc2::from_fits(
          moc2_card(
            ready,
            if key == "JDREF" || key == "DATEREF" {
              slot + 2
            } else {
              slot + 4
            },
            key,
            value,
          ),
          l,
        )
      })
    }
    for
      (key, value) in [
        ("TCTYP1", "'TDB'"),
        ("TCTYP1", "'UTC'"),
        ("TUNIT1", "'d'"),
        ("JDREFI", "1"),
        ("JDREFF", ".5"),
        ("MJDREF", "-2400000.50000000001"),
      ] {
      moc2_reject(() => Moc2::from_fits(moc2_card(raw, slot, key, value), l))
    }
  }
}

///|
test "TCB can explicitly declare JD zero in equivalent exact forms" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/212000000000000001", l)
  let raw = m.to_fits(l)
  for
    (key, value) in [
      ("JDREF", "+0.0D1"),
      ("MJDREF", "-2400000.5"),
      ("MJDREF", "-2.40000050E6"),
      ("TIMEOFFS", "-0.0"),
      ("TCUNI1", "'us'"),
      ("TCDLT1", "1.0"),
    ] {
    assert_true(Moc2::from_fits(moc2_card(raw, 15, key, value), l).equals(m))
  }
  for (whole, frac) in [("-2400001", "0.5"), ("-2400000", "-0.5")] {
    let split = moc2_card(
      moc2_card(raw, 15, "MJDREFI", whole),
      16,
      "MJDREFF",
      frac,
    )
    assert_true(Moc2::from_fits(split, l).equals(m))
    assert_true(
      Moc2::from_fits(moc2_card(split, 17, "JDREF", "1"), l).equals(m),
    )
  }
}

///|
test "FITS scalar TFORM suffixes preserve the declared storage type" {
  let l = MocLimits::default()
  for
    (text, uniq, form) in [
      ("t61/1 s29/3", false, "'1K:RAW'"),
      ("t61/4", false, "'K1'"),
      ("29/42", false, "'01K1'"),
      ("12/555", true, "'J:unit''s/1' / integer"),
    ] {
    let m = Moc2::from_ascii(text, l)
    let buf = moc2_card(m.to_fits(l, nuniq=uniq), 8, "TFORM1", form)
    assert_true(Moc2::from_fits(buf, l).equals(m))
  }
  let raw = Moc2::from_ascii("t61/1 s29/3", l).to_fits(l)
  for
    form in [
      "'2K:RAW'", "'0K:RAW'", "'1J:RAW'", "'1D:K'", "'1k:raw'", "'1K'junk", "'K:unterminated''",
    ] {
    moc2_reject(() => Moc2::from_fits(moc2_card(raw, 8, "TFORM1", form), l))
  }
}

///|
test "primary column transforms cannot rescale MOC time ranges" {
  let l = MocLimits::default()
  for (text, slot) in [("t61/1", 15), ("t61/1 s29/2", 17)] {
    let m = Moc2::from_ascii(text, l)
    let axis = moc2_card(
      moc2_card(m.to_fits(l), slot, "TCTYP1", "'TIME'"),
      slot + 1,
      "TCUNI1",
      "'us'",
    )
    let raw = moc2_time_frame(axis, slot + 2)
    for key in ["TC1_1", "TCD1_1", "TP1_1", "TPC1_1"] {
      for v in ["2", "1.00000000000000001", "0.5"] {
        moc2_reject(() => Moc2::from_fits(moc2_card(raw, slot + 4, key, v), l))
      }
      assert_true(
        Moc2::from_fits(moc2_card(raw, slot + 4, key, "1.0"), l).equals(m),
      )
    }
    let pc = moc2_card(raw, slot + 4, "TPC1_1", "1")
    for key in ["TCD1_1", "TC1_1", "TP1_1"] {
      moc2_reject(() => Moc2::from_fits(moc2_card(pc, slot + 5, key, "1"), l))
    }
    for
      (key, v) in [
        ("TCROT1", "90"),
        ("TCDE1", "3"),
        ("TCRV1", "1"),
        ("TCRP1", "1"),
        ("TC1_2", "4"),
        ("TCDE2", "1"),
        ("TCUN1", "'s'"),
        ("TCTY1", "'UTC'"),
      ] {
      moc2_reject(() => {
        Moc2::from_fits(moc2_card(m.to_fits(l), slot, key, v), l)
      })
    }
    // An alternate WCS is not the primary axis of the MOC stream.
    assert_true(
      Moc2::from_fits(moc2_card(raw, slot + 4, "TC1_1A", "2"), l).equals(m),
    )
  }
}

///|
test "legacy TIME spelling inherits TCB without folding case of physical units" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/1", l)
  for key in ["TCTYP1", "TCTY1"] {
    for v in ["'time'", "'TiMe'", "'TIME'"] {
      let axis = moc2_card(m.to_fits(l), 15, key, v)
      let raw = moc2_card(moc2_time_frame(axis, 16), 18, "TCUNI1", "'us'")
      assert_true(Moc2::from_fits(raw, l).equals(m))
      moc2_reject(() => Moc2::from_fits(moc2_card(raw, 18, "TCUNI1", "'US'"), l))
    }
  }
}

///|
test "FITS time axes inherit explicit global units unless the column overrides them" {
  let l = MocLimits::default()
  for (text, slot) in [("t61/1", 15), ("t61/1 s29/3", 17)] {
    let m = Moc2::from_ascii(text, l)
    let raw = m.to_fits(l)
    for
      (k, v) in [("TCTYP1", "'TCB'"), ("TCTY1", "'time'"), ("TTYPE1", "'TIME'")] {
      let typed = moc2_card(raw, if k == "TTYPE1" { 9 } else { slot }, k, v)
      let j = if k == "TTYPE1" { slot } else { slot + 1 }
      let axis = moc2_time_frame(typed, j)
      let i = j + 2
      for unit in ["'d'", "'s'", "'ms'"] {
        let inconsistent = moc2_card(axis, i, "TIMEUNIT", unit)
        moc2_reject(() => Moc2::from_fits(inconsistent, l))
        for col in ["TCUNI1", "TUNIT1"] {
          assert_true(
            Moc2::from_fits(moc2_card(inconsistent, i + 1, col, "'us'"), l).equals(
              m,
            ),
          )
        }
      }
      assert_true(
        Moc2::from_fits(moc2_card(axis, i, "TIMEUNIT", "'us'"), l).equals(m),
      )
    }
    // Non-axis time metadata may describe the observation, not the
    // encoded RANGE endpoints whose unit is fixed by MOC 2.0.
    assert_true(
      Moc2::from_fits(moc2_card(raw, slot, "TIMEUNIT", "'d'"), l).equals(m),
    )
  }
}

///|
test "FITS a single epoch wins over either incomplete split" {
  let l = MocLimits::default()
  for (txt, i) in [("t61/1", 15), ("t61/2 s29/1", 17)] {
    let m = Moc2::from_ascii(txt, l)
    let raw = m.to_fits(l)
    for (k, v) in [("MJDREF", "-2400000.5"), ("JDREF", "0")] {
      for (suffix, part) in [("I", "-2400000"), ("F", "0.5")] {
        let split = moc2_card(raw, i, k + suffix, part)
        assert_true(Moc2::from_fits(moc2_card(split, i + 1, k, v), l).equals(m))
        moc2_reject(() => Moc2::from_fits(moc2_card(split, i + 1, k, "1"), l))
      }
    }
  }
}

///|
test "FITS split epoch wins over single and MJD wins over JD and DATEREF" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/1", l)
  let raw = moc2_card(m.to_fits(l), 15, "DATEREF", "'2000-01-01'")
  for (k, whole, part) in [("MJDREF", "-2400001", ".5"), ("JDREF", "0", "0")] {
    let single = moc2_card(raw, 16, k, "1")
    let split = moc2_card(
      moc2_card(single, 17, k + "I", whole),
      18,
      k + "F",
      part,
    )
    assert_true(Moc2::from_fits(split, l).equals(m))
    let good = moc2_card(
      raw,
      16,
      k,
      if k == "JDREF" {
        "0"
      } else {
        "-2400000.5"
      },
    )
    let conflict = moc2_card(
      moc2_card(good, 17, k + "I", "1"),
      18,
      k + "F",
      "0",
    )
    moc2_reject(() => Moc2::from_fits(conflict, l))
    moc2_reject(() => {
      Moc2::from_fits(moc2_card(good, 17, k + "F", "INVALID"), l)
    })
  }
  let jd = moc2_card(raw, 16, "JDREF", "0")
  assert_true(Moc2::from_fits(jd, l).equals(m))
  moc2_reject(() => Moc2::from_fits(moc2_card(jd, 17, "MJDREF", "1"), l))
}

///|
test "FITS column reference position overrides the table default" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/1 s29/3", l)
  let raw = moc2_card(m.to_fits(l), 17, "TREFPOS", "'GEOCENTER'")
  assert_true(
    Moc2::from_fits(moc2_card(raw, 18, "TRPOS1", "'BARYCENTER'"), l).equals(m),
  )
  moc2_reject(() => {
    Moc2::from_fits(moc2_card(raw, 18, "TRPOS1", "'TOPOCENTER'"), l)
  })
}

///|
test "FITS equinox alone implies a non-ICRS default even for column keywords" {
  let l = MocLimits::default()
  for
    (s, uniq, i) in [
      ("29/0", false, 15),
      ("8/1", true, 15),
      ("t61/2 s29/0", false, 17),
    ] {
    let m = Moc2::from_ascii(s, l)
    let raw = m.to_fits(l, nuniq=uniq)
    for k in ["EQUINOX", "EQUI1", "EPOCH"] {
      for v in ["1950.0", "2000.0"] {
        let eq = moc2_card(raw, i, k, v)
        moc2_reject(() => Moc2::from_fits(eq, l))
        for frame in ["RADESYS", "RADE1"] {
          assert_true(
            Moc2::from_fits(moc2_card(eq, i + 1, frame, "'ICRS'"), l).equals(m),
          )
        }
      }
    }
    assert_true(
      Moc2::from_fits(moc2_card(raw, -4, "EQUINOX", "1950.0"), l).equals(m),
    )
    assert_true(
      Moc2::from_fits(moc2_card(raw, i, "EQUINOXA", "1950.0"), l).equals(m),
    )
  }
  let t = Moc2::from_ascii("t61/1", l)
  assert_true(
    Moc2::from_fits(moc2_card(t.to_fits(l), 15, "EQUINOX", "1950.0"), l).equals(
      t,
    ),
  )
}

///|
test "declared FITS time axes cannot silently default to MJD zero, seconds or topocenter" {
  let l = MocLimits::default()
  for (text, slot) in [("t61/1", 15), ("t61/1 s29/2", 17)] {
    let m = Moc2::from_ascii(text, l)
    let data = m.to_fits(l)
    assert_true(Moc2::from_fits(data, l).equals(m))
    for
      (k, v) in [("TCTYP1", "'TCB'"), ("TCTY1", "'time'"), ("TTYPE1", "'TIME'")] {
      let a = moc2_card(data, if k == "TTYPE1" { 9 } else { slot }, k, v)
      let i = if k == "TTYPE1" { slot } else { slot + 1 }
      let us = moc2_card(a, i, "TUNIT1", "'us'")
      let no_epoch = moc2_card(us, i + 1, "TREFPOS", "'BARYCENTER'")
      moc2_reject(() => Moc2::from_fits(no_epoch, l))
      moc2_reject(() => Moc2::from_fits(moc2_card(us, i + 1, "JDREF", "0"), l))
      let no_unit = moc2_card(
        moc2_card(a, i, "TRPOS1", "'BARYCENTER'"),
        i + 1,
        "MJDREF",
        "-2400000.5",
      )
      moc2_reject(() => Moc2::from_fits(no_unit, l))
      assert_true(
        Moc2::from_fits(moc2_card(no_epoch, i + 2, "JDREF", "0"), l).equals(m),
      )
      assert_true(
        Moc2::from_fits(moc2_card(no_unit, i + 2, "TIMEUNIT", "'us'"), l).equals(
          m,
        ),
      )
    }
  }
}

///|
test "mandatory FITS cards require fixed value columns and the correct HDU" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/1", l)
  let raw = m.to_fits(l)
  for i in [0, 80, 160, 2960, 3040, 3120, 3200, 3280, 3360, 3440] {
    let a = raw.to_array()
    a[i + 10] = a[i + 29]
    a[i + 29] = 32
    moc2_reject(() => Moc2::from_fits(Bytes::from_array(a), l))
    let b = raw.to_array()
    b[i + 30] = b[i + 29]
    b[i + 29] = 32
    moc2_reject(() => Moc2::from_fits(Bytes::from_array(b), l))
  }
  for i in [2880, 3520] {
    let a = raw.to_array()
    for j = 79; j > 10; j = j - 1 {
      a[i + j] = a[i + j - 1]
    }
    a[i + 10] = 32
    moc2_reject(() => Moc2::from_fits(Bytes::from_array(a), l))
  }
  for
    (slot, key, value) in [
      (15, "SIMPLE", "T"),
      (15, "EXTEND", "T"),
      (-4, "XTENSION", "'BINTABLE'"),
      (-4, "GROUPS", "T"),
      (-4, "EXTEND", "T"),
    ] {
    moc2_reject(() => Moc2::from_fits(moc2_card(raw, slot, key, value), l))
  }
  assert_true(
    Moc2::from_fits(moc2_card(raw, -3, "AUTHOR", "'observer'"), l).equals(m),
  )
}

///|
test "primary CD takes precedence over legacy time scaling and rotation" {
  let l = MocLimits::default()
  for (text, slot) in [("t61/1", 15), ("t61/1 s29/2", 17)] {
    let m = Moc2::from_ascii(text, l)
    let axis = moc2_card(
      moc2_card(m.to_fits(l), slot, "TCTYP1", "'TCB'"),
      slot + 1,
      "TCUNI1",
      "'us'",
    )
    let raw = moc2_time_frame(axis, slot + 2)
    for cd in ["TCD1_1", "TC1_1"] {
      for key in ["TCDLT1", "TCDE1", "TCROT1"] {
        let legacy = moc2_card(raw, slot + 4, key, "2")
        let f = moc2_card(legacy, slot + 5, cd, "1")
        assert_true(Moc2::from_fits(f, l).equals(m))
        moc2_reject(() => Moc2::from_fits(legacy, l))
        moc2_reject(() => {
          Moc2::from_fits(moc2_card(legacy, slot + 5, cd, "0.5"), l)
        })
        moc2_reject(() => Moc2::from_fits(moc2_card(f, slot + 4, key, "'2'"), l))
        moc2_reject(() => {
          Moc2::from_fits(moc2_card(f, slot + 4, key, "NOTNUM"), l)
        })
      }
    }
  }
}

///|
test "FITS affine reference pixels cancel only against the exact reference value" {
  let l = MocLimits::default()
  for (text, slot) in [("t61/100", 15), ("t61/100 s29/2", 17)] {
    let m = Moc2::from_ascii(text, l)
    let axis = moc2_card(
      moc2_card(m.to_fits(l), slot, "TCTYP1", "'TCB'"),
      slot + 1,
      "TCUNI1",
      "'us'",
    )
    let raw = moc2_time_frame(axis, slot + 2)
    for
      (p, v, ok) in [
        ("1", "1", true),
        ("-2.50", "-25D-1", true),
        ("+0.125E1", "1.25000", true),
        ("-0.0", "0E35", true),
        ("9007199254740993", "9007199254740992", false),
        ("1", "1.00000000000000001", false),
        ("1E-400", "1E-401", false),
        ("1E-400", "0", false),
        ("2", "-2", false),
        ("2.", "NaN", false),
      ] {
      let frame = moc2_card(
        moc2_card(raw, slot + 4, "TCRPX1", p),
        slot + 5,
        "TCRVL1",
        v,
      )
      for card in [frame, moc2_card(frame, slot + 6, "TCD1_1", "1")] {
        if ok {
          assert_true(Moc2::from_fits(card, l).equals(m))
        } else {
          moc2_reject(() => Moc2::from_fits(card, l))
        }
      }
    }
  }
}

///|
test "FITS time PC and increment must jointly encode an exact unit slope" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/100", l)
  let axis = moc2_card(
    moc2_card(m.to_fits(l), 15, "TCTYP1", "'TIME'"),
    16,
    "TCUNI1",
    "'us'",
  )
  let raw = moc2_time_frame(axis, 17)
  for
    (pc, scale, ok) in [
      ("0.5", "2", true),
      ("-1", "-1", true),
      ("0.125", "8", true),
      ("25.00", "4D-2", true),
      ("0.02", "50", true),
      ("2", "-0.5", false),
      ("3", "0.333333333333333333", false),
      ("2", "0.50000000000000001", false),
      ("1E-400", "1E401", false),
      ("0", "0", false),
    ] {
    let raw = moc2_card(moc2_card(raw, 19, "TPC1_1", pc), 20, "TCDLT1", scale)
    if ok {
      assert_true(Moc2::from_fits(raw, l).equals(m))
    } else {
      moc2_reject(() => Moc2::from_fits(raw, l))
    }
  }
}

///|
test "FITS barycentric time reference positions use three significant letters" {
  let l = MocLimits::default()
  for (text, slot) in [("t61/1", 15), ("t61/1 s29/2", 17)] {
    let m = Moc2::from_ascii(text, l)
    let raw = m.to_fits(l)
    for key in ["TREFPOS", "TRPOS1"] {
      for position in ["'BARYCENT'", "'BARYCENTRE'", "'BAR'", "'BARYCENTER'"] {
        let data = moc2_card(raw, slot, key, position)
        assert_true(Moc2::from_fits(data, l).equals(m))
      }
      for
        wrong in [
          "'BA'", "'BarYCent'", "'EMBARYCENTER'", "'GEOCENTR'", "' BAR'",
        ] {
        moc2_reject(() => Moc2::from_fits(moc2_card(raw, slot, key, wrong), l))
      }
    }
    let topo = moc2_card(raw, slot, "TREFPOS", "'TOPOCENT'")
    let bar = moc2_card(topo, slot + 1, "TRPOS1", "'BARYCENT'")
    assert_true(Moc2::from_fits(bar, l).equals(m))
    let other = moc2_card(bar, slot, "TREFPOS", "'BARYCENTRE'")
    moc2_reject(() => {
      Moc2::from_fits(moc2_card(other, slot + 1, "TRPOS1", "'EMBARYCE'"), l)
    })
  }
}

///|
test "a spatial MOC cannot relabel its unique integer column as a time axis" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("29/1", l)
  for uniq in [true, false] {
    let data = m.to_fits(l, nuniq=uniq)
    for
      (key, value) in [
        ("TCTYP1", "'TIME'"),
        ("TCTY1", "'TCB'"),
        ("TCTYP1", "'UTC'"),
        ("TTYPE1", "'TiMe'"),
      ] {
      let axis = moc2_card(
        data,
        if key == "TTYPE1" {
          9
        } else {
          15
        },
        key,
        value,
      )
      moc2_reject(() => Moc2::from_fits(axis, l))
    }
    let stamp = moc2_card(data, 15, "TIMESYS", "'UTC'")
    assert_true(Moc2::from_fits(stamp, l).equals(m))
  }
}

///|
test "FITS time coordinate algorithms do not turn an index into a clock" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("29/1", l)
  for uniq in [true, false] {
    let data = m.to_fits(l, nuniq=uniq)
    for value in ["'TIME-LOG'", "'UTC--TAB'", "'TT---LOG'", "'TCB--LOG'"] {
      let axis = moc2_card(data, 15, "TCTYP1", value)
      let reference = moc2_card(axis, 16, "TCRVL1", "1.0")
      let clock = moc2_card(reference, 17, "TCUNI1", "'s'")
      moc2_reject(() => Moc2::from_fits(clock, l))
    }
  }
}

///|
test "FITS singleton arrays cannot declare a primary vector WCS" {
  let l = MocLimits::default()
  for
    (text, uniq, slot) in [
      ("29/1", false, 15),
      ("12/1", true, 15),
      ("t61/1", false, 15),
      ("t61/1 s29/1", false, 17),
    ] {
    let m = Moc2::from_ascii(text, l)
    let shape = moc2_card(m.to_fits(l, nuniq=uniq), slot, "TDIM1", "'(1)'")
    let axis = moc2_card(shape, slot + 1, "1CTYP1", "'TIME'")
    moc_expect_error(InvalidData, () => Moc2::from_fits(axis, l) |> ignore)
    let frame = moc2_time_frame(axis, slot + 2)
    let clock = moc2_card(frame, slot + 4, "TIMEUNIT", "'us'")
    let scaled = moc2_card(clock, slot + 5, "1CDLT1", "2")
    moc_expect_error(InvalidData, () => Moc2::from_fits(scaled, l) |> ignore)
  }
}

///|
test "FITS vector transforms do not require an explicit type or shape" {
  let l = MocLimits::default()
  let m = Moc2::from_ascii("t61/1", l)
  let raw = m.to_fits(l)
  for
    (key, value) in [
      ("WCAX1", "1"),
      ("1CUNI1", "'s'"),
      ("1CRVL1", "3"),
      ("1CRPX1", "3"),
      ("1CDLT1", "2"),
      ("2CROT1", "90"),
      ("11PC1", "2"),
      ("11CD1", "2"),
      ("1PV1_0", "2"),
      ("1S1_2", "'a'"),
    ] {
    let data = moc2_card(raw, 15, key, value)
    moc_expect_error(InvalidData, () => Moc2::from_fits(data, l) |> ignore)
  }
  let mut data = moc2_card(raw, 15, "TDIM1", "'(1)'")
  for
    (slot, key, value) in [
      (16, "1CTY1A", "'UTC'"),
      (17, "1CDE1A", "2"),
      (18, "11PC1A", "2"),
      (19, "1PV1_0A", "2"),
      (20, "WCAX1A", "1"),
      (21, "DOBS1", "'2020-01-01'"),
      (22, "CTYPE1", "'UTC'"),
      (23, "1CTYP2", "'UTC'"),
    ] {
    data = moc2_card(data, slot, key, value)
  }
  assert_true(Moc2::from_fits(data, l).equals(m))
}
