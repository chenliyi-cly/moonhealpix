///|
/// IVOA MOC 2.0. All ranges are half-open at absolute order 29 or 61.
/// No expansion into finest cells, even for a full sky or time line.
#derive(Eq)
priv struct Span64 {
  lo : Int64
  hi : Int64
}

///|
/// A time slice with constant spatial coverage. For a one-axis MOC
/// the single slice spans a dummy unit interval and holds that axis.
#derive(Eq)
priv struct Slice64 {
  start : Int64
  stop : Int64
  spans : Array[Span64]
}

///|
/// Negative order means the corresponding axis is absent.
struct Moc2 {
  so : Int32
  time : Int32
  rows : Array[Slice64]
}

///|
pub fn Moc2::space_order(self : Moc2) -> Int32? {
  if self.so < 0 {
    None
  } else {
    Some(self.so)
  }
}

///|
pub fn Moc2::time_order(self : Moc2) -> Int32? {
  if self.time < 0 {
    None
  } else {
    Some(self.time)
  }
}

///|
pub fn Moc2::equals(self : Moc2, other : Moc2) -> Bool {
  self.so == other.so && self.time == other.time && self.rows == other.rows
}

///|
fn axis_unit(time : Bool, order : Int32) -> Int64 raise HealpixError {
  if order < 0 || order > (if time { 61 } else { 29 }) {
    raise InvalidOrder(order)
  }
  1L << (if time { 61 - order } else { 2 * (29 - order) })
}

///|
fn axis_end(time : Bool) -> Int64 {
  if time {
    4611686018427387904L
  } else {
    3458764513820540928L
  }
}

///|
priv struct MocBudget {
  mut ranges : Int32
  mut cells : Int32
}

///|
fn MocBudget::take(self : MocBudget, n : Int32) -> Unit raise HealpixError {
  if n > self.ranges {
    raise ResourceLimit
  }
  self.ranges -= n
}

///|
fn MocBudget::cell(self : MocBudget) -> Unit raise HealpixError {
  if self.cells == 0 {
    raise ResourceLimit
  }
  self.cells -= 1
}

///|
fn moc_budget(l : MocLimits) -> MocBudget {
  { ranges: l.max_ranges, cells: l.max_cells, }
}

///|
fn span_push(out : Array[Span64], lo : Int64, hi : Int64) -> Unit {
  let i = out.length() - 1
  if i >= 0 && out[i].hi >= lo {
    out[i] = { lo: out[i].lo, hi: out[i].hi.max(hi), }
  } else {
    out.push({ lo, hi, })
  }
}

///|
fn axis_normalize(raw : Array[Span64]) -> Array[Span64] raise HealpixError {
  raw.sort_by_key(r => r.lo)
  let out : Array[Span64] = []
  for r in raw {
    if !out.is_empty() && out[out.length() - 1].hi > r.lo {
      raise InvalidData
    }
    span_push(out, r.lo, r.hi)
  }
  out
}

///|
fn axis_only(time : Bool, order : Int32, spans : Array[Span64]) -> Moc2 {
  {
    so: if time {
      -1
    } else {
      order
    },
    time: if time {
      order
    } else {
      -1
    },
    rows: if spans.is_empty() {
      []
    } else {
      [{ start: 0L, stop: 1L, spans, }]
    },
  }
}

///|
fn Moc2::single(self : Moc2) -> Array[Span64] {
  if self.rows.is_empty() {
    []
  } else {
    self.rows[0].spans
  }
}

///|
fn Moc2::paired(self : Moc2) -> Bool {
  self.so >= 0 && self.time >= 0
}

///|
/// Coalesce consecutive equal footprints, without confusing disjoint times.
fn slice_push(
  rows : Array[Slice64],
  start : Int64,
  stop : Int64,
  spans : Array[Span64],
) -> Unit raise HealpixError {
  if spans.is_empty() {
    return
  }
  let i = rows.length() - 1
  if i >= 0 {
    if start < rows[i].stop {
      raise InvalidData
    }
    if start == rows[i].stop && rows[i].spans == spans {
      rows[i] = { start: rows[i].start, stop, spans, }
      return
    }
  }
  rows.push({ start, stop, spans, })
}

///|
/// Both parsers and writers already charge each encoded time and sky range.
/// A T by S group adds only (T-1)*(S-1) further associations: the first
/// row and column are accounted for. Check before multiplying (Int32).
fn MocBudget::associations(
  b : MocBudget,
  t : Int32,
  s : Int32,
) -> Unit raise HealpixError {
  if t > 1 && s > 1 {
    if t - 1 > b.ranges / (s - 1) {
      raise ResourceLimit
    }
    b.take((t - 1) * (s - 1))
  }
}

///|
/// Adjacent entries with the same footprint may be separated by a time gap.
/// Share the footprint but retain each disjoint interval, in temporal order.
fn Moc2::group_end(self : Moc2, start : Int32) -> Int32 {
  let mut end = start + 1
  while end < self.rows.length() &&
        self.rows[end].spans == self.rows[start].spans {
    end += 1
  }
  end
}

///|
/// Charge the logical Cartesian product before materializing any rows.
fn slice_group(
  rows : Array[Slice64],
  times : Array[Span64],
  sky : Array[Span64],
  budget : MocBudget,
) -> Unit raise HealpixError {
  if times.is_empty() != sky.is_empty() {
    raise InvalidData
  }
  budget.associations(times.length(), sky.length())
  for t in times {
    slice_push(rows, t.lo, t.hi, sky)
  }
}

///|
/// A greedy maximal aligned block cannot contain redundant siblings.
priv struct WideCell {
  order : Int32
  index : Int64
}

///|
fn axis_cells(
  spans : Array[Span64],
  time : Bool,
  budget : MocBudget,
) -> Array[WideCell] raise HealpixError {
  let out : Array[WideCell] = []
  for r in spans {
    let mut pos = r.lo
    while pos < r.hi {
      budget.cell()
      let mut order = 0
      let mut unit = axis_unit(time, 0)
      while unit > r.hi - pos || pos % unit != 0L {
        order += 1
        unit = unit / (if time { 2L } else { 4L })
      }
      out.push({ order, index: pos / unit, })
      pos += unit
    }
  }
  out.sort_by((a, b) => {
    if a.order == b.order {
      a.index.compare(b.index)
    } else {
      a.order.compare(b.order)
    }
  })
  out
}

///|
/// Query at absolute depth. Time is TCB microseconds since JD 0 at SSB.
pub fn Moc2::contains(
  self : Moc2,
  pixel29 : Int64?,
  micros : Int64?,
) -> Bool raise HealpixError {
  if (pixel29 is Some(_)) != (self.so >= 0) ||
    (micros is Some(_)) != (self.time >= 0) {
    raise InvalidData
  }
  let p = pixel29.unwrap_or(0L)
  let t = micros.unwrap_or(0L)
  if p < 0L || t < 0L || p >= axis_end(false) || t >= axis_end(true) {
    raise InvalidRange
  }
  let at = if self.paired() { t } else { 0L }
  let x = if self.so < 0 { t } else { p }
  for row in self.rows {
    if at < row.start {
      return false
    }
    if at < row.stop {
      for r in row.spans {
        if x < r.lo {
          return false
        }
        if x < r.hi {
          return true
        }
      }
      return false
    }
  }
  false
}
