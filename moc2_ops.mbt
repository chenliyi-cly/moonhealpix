///|
/// Boolean operations on maximal half-open intervals. A sweep over
/// endpoints avoids ever expanding a large interval into individual pixels.
priv enum AxisOp {
  Join
  Common
  Minus
}

///|
fn axis_op(
  a : Array[Span64],
  c : Array[Span64],
  op : AxisOp,
  b : MocBudget,
) -> Array[Span64] raise HealpixError {
  b.take(a.length() + c.length())
  let out = []
  let mut i = 0
  let mut j = 0
  let mut prev = 0L
  while i < 2 * a.length() || j < 2 * c.length() {
    let x = if i >= 2 * a.length() {
      9223372036854775807L
    } else if i % 2 == 0 {
      a[i / 2].lo
    } else {
      a[i / 2].hi
    }
    let y = if j >= 2 * c.length() {
      9223372036854775807L
    } else if j % 2 == 0 {
      c[j / 2].lo
    } else {
      c[j / 2].hi
    }
    let next = x.min(y)
    let keep = match op {
      Join => i % 2 == 1 || j % 2 == 1
      Common => i % 2 == 1 && j % 2 == 1
      Minus => i % 2 == 1 && j % 2 == 0
    }
    if keep && prev < next {
      span_push(out, prev, next)
    }
    if x == next {
      i += 1
    }
    if y == next {
      j += 1
    }
    prev = next
  }
  out
}

///|
fn cover_axis(spans : Array[Span64], unit : Int64) -> Array[Span64] {
  let out = []
  for s in spans {
    span_push(out, s.lo / unit * unit, ((s.hi - 1L) / unit + 1L) * unit)
  }
  out
}

///|
/// Different slices can meet in one coarse time bin. Combine every
/// footprint touching that bin before doing the requested set operation.
fn Moc2::coarsen(
  self : Moc2,
  so : Int32,
  to : Int32,
  b : MocBudget,
) -> Moc2 raise HealpixError {
  if self.so == so && self.time == to {
    return self
  }
  if !self.paired() {
    b.take(self.single().length())
    return axis_only(
      so < 0,
      so.max(to),
      cover_axis(self.single(), axis_unit(so < 0, so.max(to))),
    )
  }
  let scale = axis_unit(true, to)
  let pixel = axis_unit(false, so)
  let rows : Array[Slice64] = []
  // Only the last bin touched by a slice can also contain a later slice.
  // Emit the uncontested prefix intact, then union that bin in one sort.
  let mut i = 0
  let mut cursor = 0L
  while i < self.rows.length() {
    let r = self.rows[i]
    let start = cursor.max(r.start / scale * scale)
    let stop = ((r.stop - 1L) / scale + 1L) * scale
    b.take(1 + r.spans.length())
    i += 1
    if i == self.rows.length() || self.rows[i].start >= stop {
      slice_push(rows, start, stop, cover_axis(r.spans, pixel))
      continue
    }
    let bin = stop - scale
    if start < bin {
      // The prefix and the shared bin both visit this footprint.
      b.take(r.spans.length())
      slice_push(rows, start, bin, cover_axis(r.spans, pixel))
    }
    let candidates = r.spans.copy()
    while i < self.rows.length() && self.rows[i].start < stop {
      let next = self.rows[i]
      b.take(1 + next.spans.length())
      for s in next.spans {
        candidates.push(s)
      }
      // A straddling observation also contributes beyond this bin.
      if next.stop > stop {
        break
      }
      i += 1
    }
    candidates.sort_by_key(s => s.lo)
    slice_push(rows, bin, stop, cover_axis(candidates, pixel))
    cursor = stop
  }
  { so, time: to, rows, }
}

///|
/// Walk only overlapping time slices. A grouped STMOC shares its immutable
/// footprint across gaps, so the last pair suffices without a growing cache.
fn intersect_slices(
  a : Array[Slice64],
  c : Array[Slice64],
  b : MocBudget,
) -> Array[Slice64] raise HealpixError {
  let rows = []
  let mut i = 0
  let mut j = 0
  let mut left = []
  let mut right = []
  let mut sky = []
  while i < a.length() && j < c.length() {
    b.take(1)
    let x = a[i]
    let y = c[j]
    let start = x.start.max(y.start)
    let stop = x.stop.min(y.stop)
    if start < stop {
      if physical_equal(left, x.spans) && physical_equal(right, y.spans) {
        // Even a shared result must pay for every logical association.
        b.take(sky.length())
      } else {
        left = x.spans
        right = y.spans
        sky = axis_op(left, right, Common, b)
      }
      slice_push(rows, start, stop, sky)
    }
    if x.stop == stop {
      i += 1
    }
    if y.stop == stop {
      j += 1
    }
  }
  rows
}

///|
fn Moc2::combine(
  self : Moc2,
  other : Moc2,
  op : AxisOp,
  b : MocBudget,
  surface : Bool,
) -> Moc2 raise HealpixError {
  if (self.so < 0) != (other.so < 0) || (self.time < 0) != (other.time < 0) {
    raise IncompatibleGrid
  }
  let so = if surface { self.so.max(other.so) } else { self.so.min(other.so) }
  let to = if surface {
    self.time.max(other.time)
  } else {
    self.time.min(other.time)
  }
  let a = if surface { self } else { self.coarsen(so, to, b) }
  let c = if surface { other } else { other.coarsen(so, to, b) }
  if !self.paired() {
    return axis_only(so < 0, so.max(to), axis_op(a.single(), c.single(), op, b))
  }
  if op is Common {
    return { so, time: to, rows: intersect_slices(a.rows, c.rows, b), }
  }
  let rows = []
  let mut i = 0
  let mut j = 0
  let mut pos = 0L
  while i < a.rows.length() || j < c.rows.length() {
    let mut next = axis_end(true)
    let mut left = []
    let mut right = []
    if i < a.rows.length() {
      let r = a.rows[i]
      if pos < r.start {
        next = r.start
      } else {
        next = r.stop
        left = r.spans
      }
    }
    if j < c.rows.length() {
      let r = c.rows[j]
      if pos < r.start {
        next = next.min(r.start)
      } else {
        next = next.min(r.stop)
        right = r.spans
      }
    }
    let sky = axis_op(left, right, op, b)
    if !sky.is_empty() {
      b.take(1)
      slice_push(rows, pos, next, sky)
    }
    if i < a.rows.length() && next == a.rows[i].stop {
      i += 1
    }
    if j < c.rows.length() && next == c.rows[j].stop {
      j += 1
    }
    pos = next
  }
  { so, time: to, rows, }
}

///|
/// §7.3 observation convention by default. surface=true uses finer orders.
pub fn Moc2::union(
  self : Moc2,
  other : Moc2,
  limits : MocLimits,
  surface~ : Bool = false,
) -> Moc2 raise HealpixError {
  self.combine(other, Join, moc_budget(limits), surface)
}

///|
pub fn Moc2::intersection(
  self : Moc2,
  other : Moc2,
  limits : MocLimits,
  surface~ : Bool = false,
) -> Moc2 raise HealpixError {
  self.combine(other, Common, moc_budget(limits), surface)
}

///|
pub fn Moc2::difference(
  self : Moc2,
  other : Moc2,
  limits : MocLimits,
  surface~ : Bool = false,
) -> Moc2 raise HealpixError {
  self.combine(other, Minus, moc_budget(limits), surface)
}

///|
pub fn Moc2::complement(
  self : Moc2,
  limits : MocLimits,
) -> Moc2 raise HealpixError {
  let full : Array[Span64] = [{ lo: 0L, hi: axis_end(self.so < 0), }]
  let domain : Moc2 = if self.paired() {
    {
      so: self.so,
      time: self.time,
      rows: [{ start: 0L, stop: axis_end(true), spans: full, }],
    }
  } else {
    axis_only(self.so < 0, self.so.max(self.time), full)
  }
  domain.difference(self, limits)
}

///|
/// Exact promotion of a Grid-based ICRS MOC without a text round trip.
pub fn Moc::to_moc2(self : Moc) -> Moc2 {
  axis_only(
    false,
    self.order,
    self.coverage.spans.map(r => Span64::{
      lo: r.start.to_int64() << 32,
      hi: r.end.to_int64() << 32,
    }),
  )
}

///|
/// For observations, select the joint resolution before the first intersection.
/// A pairwise fold would discard disjoint fine cells sharing a coarser cell.
pub fn Moc2::intersection_all(
  self : Moc2,
  others : Array[Moc2],
  limits : MocLimits,
) -> Moc2 raise HealpixError {
  let b = moc_budget(limits)
  b.take(others.length())
  let mut so = self.so
  let mut to = self.time
  for m in others {
    if (so < 0) != (m.so < 0) || (to < 0) != (m.time < 0) {
      raise IncompatibleGrid
    }
    so = so.min(m.so)
    to = to.min(m.time)
  }
  let mut result = self.coarsen(so, to, b)
  for m in others {
    result = result.combine(m, Common, b, false)
  }
  result
}
