///|
/// FITS 4.0 cards, blocks and network byte order for IVOA MOC 2.0 §§4–6.
fn fits_card(out : Array[Byte], key : String, value : String) -> Unit {
  let prefix = key + String::make(8 - key.length(), ' ')
  let card = if key == "END" {
    prefix
  } else if value.has_prefix("'") {
    prefix + "= " + value
  } else {
    prefix + "= " + String::make(20 - value.length(), ' ') + value
  }
  for i = 0; i < 80; i = i + 1 {
    out.push(if i < card.length() { card.at(i).to_int().to_byte() } else { 32 })
  }
}

///|
fn fits_end(out : Array[Byte]) -> Unit {
  fits_card(out, "END", "")
  while out.length() % 2880 != 0 {
    out.push(32)
  }
}

///|
fn fits_words(
  words : Array[Int64],
  lo : Int64,
  hi : Int64,
  flag : Bool,
  b : MocBudget,
) -> Unit raise HealpixError {
  b.take(1)
  let mask = if flag { 1L << 63 } else { 0L }
  words.push(lo | mask)
  words.push(hi | mask)
}

///|
/// Write a null primary HDU and a single-column BINTABLE.
/// RANGE for every dimension, or NUNIQ for spatial coverage only.
pub fn Moc2::to_fits(
  self : Moc2,
  limits : MocLimits,
  nuniq~ : Bool = false,
) -> Bytes raise HealpixError {
  let b = moc_budget(limits)
  let words : Array[Int64] = []
  let narrow = nuniq && self.so < 14
  if nuniq {
    if self.time >= 0 {
      raise InvalidData
    }
    for c in axis_cells(self.single(), false, b) {
      b.take(1)
      words.push((4L << (2 * c.order)) + c.index)
    }
  } else if self.paired() {
    let mut i = 0
    while i < self.rows.length() {
      let end = self.group_end(i)
      let sky = self.rows[i].spans
      b.associations(end - i, sky.length())
      while i < end {
        let row = self.rows[i]
        fits_words(words, row.start, row.stop, true, b)
        i += 1
      }
      for s in sky {
        fits_words(words, s.lo, s.hi, false, b)
      }
    }
  } else {
    for s in self.single() {
      fits_words(words, s.lo, s.hi, false, b)
    }
  }
  let out : Array[Byte] = []
  fits_card(out, "SIMPLE", "T")
  fits_card(out, "BITPIX", "8")
  fits_card(out, "NAXIS", "0")
  fits_card(out, "EXTEND", "T")
  fits_end(out)
  fits_card(out, "XTENSION", "'BINTABLE'")
  fits_card(out, "BITPIX", "8")
  fits_card(out, "NAXIS", "2")
  fits_card(out, "NAXIS1", if narrow { "4" } else { "8" })
  fits_card(out, "NAXIS2", words.length().to_string())
  fits_card(out, "PCOUNT", "0")
  fits_card(out, "GCOUNT", "1")
  fits_card(out, "TFIELDS", "1")
  fits_card(out, "TFORM1", if narrow { "'1J      '" } else { "'1K      '" })
  fits_card(
    out,
    "TTYPE1",
    if nuniq {
      "'UNIQ    '"
    } else if self.paired() {
      "'INTERLEAVED_SETS_OF_FLAGGED_RANGES'"
    } else {
      "'RANGE   '"
    },
  )
  fits_card(out, "MOCVERS", "'2.0     '")
  fits_card(
    out,
    "MOCDIM",
    if self.paired() {
      "'TIME.SPACE'"
    } else if self.so >= 0 {
      "'SPACE   '"
    } else {
      "'TIME    '"
    },
  )
  fits_card(out, "ORDERING", if nuniq { "'NUNIQ   '" } else { "'RANGE   '" })
  if self.so >= 0 {
    fits_card(out, "COORDSYS", "'C       '")
    fits_card(out, "MOCORD_S", self.so.to_string())
  }
  if self.time >= 0 {
    fits_card(out, "TIMESYS", "'TCB     '")
    fits_card(out, "MOCORD_T", self.time.to_string())
  }
  fits_end(out)
  for word in words {
    for i = (if narrow { 3 } else { 7 }); i >= 0; i = i - 1 {
      out.push((word >> (i * 8)).to_byte())
    }
  }
  while out.length() % 2880 != 0 {
    out.push(0)
  }
  Bytes::from_array(out)
}

///|
priv struct FitsStream {
  data : Bytes
  mut pos : Int32
}

///|
fn FitsStream::chars(r : FitsStream, n : Int32) -> String raise HealpixError {
  let out = StringBuilder()
  for i = 0; i < n; i = i + 1 {
    let c = r.data[r.pos].to_int()
    if c < 32 || c > 126 {
      raise InvalidData
    }
    out.write_char(c.to_char().unwrap())
    r.pos += 1
  }
  out.to_string()
}

///|
/// Only a null primary and a two-axis, one-field BINTABLE are supported.
/// Check exact indexed roots, not prefixes: e.g. NAXIS3A is not NAXISn.
/// FITS 4.0 section 4.1.2.1 forbids leading zeros on keyword indices.
fn fits_check_structure(
  key : String,
  primary : Bool,
) -> Unit raise HealpixError {
  // Neither HDU has a heap (PCOUNT = 0); the primary has no groups.
  if key == "THEAP" ||
    key == "GROUPS" ||
    (primary && key == "XTENSION") ||
    (!primary && (key == "SIMPLE" || key == "EXTEND")) ||
    (primary && (key == "PCOUNT" || key == "GCOUNT" || key == "TFIELDS")) {
    raise InvalidData
  }
  let mut i = key.length()
  while i > 0 {
    let c = key.at(i - 1).to_int()
    if c < 48 || c > 57 {
      break
    }
    i -= 1
  }
  if i == key.length() {
    return
  }
  match key[:i] {
    "NAXIS" =>
      if primary || (key != "NAXIS1" && key != "NAXIS2") {
        raise InvalidData
      }
    "TFORM"
    | "TDIM"
    | "TSCAL"
    | "TZERO"
    | "TNULL"
    | "TTYPE"
    | "TUNIT"
    | "TCTY"
    | "TCUN"
    | "TCRV"
    | "TCRP"
    | "TCDE"
    | "TCROT"
    | "TCTYP"
    | "TCUNI"
    | "TCDLT"
    | "TCRVL"
    | "TCRPX"
    | "TRPOS"
    | "RADE"
    | "EQUI"
    | "TDISP" => if primary || key[i:] != "1" { raise InvalidData }
    _ => ()
  }
}

///|
// FITS 4.0 Table 22: TDIM1 may describe a singleton, but the MOC
// reader does not interpret a vector WCS on that column. Match only
// primary axis definitions and transforms, not A..Z alternates, labels
// or observation metadata. A transform can occur without an axis type.
fn fits_primary_vector_wcs(key : String) -> Bool {
  lexmatch key[:] {
    re"^(WCAX|WCSX)1$" => true
    re"^[1-9][0-9]?(CTYP|CUNI|CRVL|CDLT|CRPX|CROT|CZPH|CPER)1$" => true
    re"^[1-9][0-9]?(CTY|CUN|CRV|CDE|CRP|CZP|CPR)1$" => true
    re"^[1-9][0-9]?[1-9][0-9]?(PC|CD)1$" => true
    re"^[1-9][0-9]?P?[VS]1_(0|[1-9][0-9]?)$" => true
    re"^[1-9][0-9]?V1_X$" => true
    _ => false
  }
}

///|
// FITS 4.0 Table 22. Resolve short and long primary pixel-list WCS
// keywords before checking duplicates. An alternate axis (A..Z suffix)
// does not replace the primary one. This table has exactly one column.
fn fits_column_key(key : String) -> String raise HealpixError {
  if fits_primary_vector_wcs(key) {
    raise InvalidData
  }
  match key {
    "TCTY1" => "TCTYP1"
    "TCUN1" => "TCUNI1"
    "TCRV1" => "TCRVL1"
    "TCRP1" => "TCRPX1"
    "TCDE1" => "TCDLT1"
    "TC1_1" | "TCD1_1" => "TCD1_1"
    "TP1_1" | "TPC1_1" => "TPC1_1"
    _ => {
      if key.length() >= 5 &&
        key.at(key.length() - 1).to_int() >= 48 &&
        key.at(key.length() - 1).to_int() <= 57 {
        for prefix in ["TPC", "TCD", "TC", "TP"] {
          if key.has_prefix(prefix) &&
            key.at(prefix.length()).to_int() >= 48 &&
            key.at(prefix.length()).to_int() <= 57 &&
            key.contains("_") {
            raise InvalidData
          }
        }
      }
      key
    }
  }
}

///|
/// Keep only structural keys, so optional COMMENT/HISTORY cards can repeat.
fn FitsStream::header(
  r : FitsStream,
  first : String,
) -> Map[String, String] raise HealpixError {
  let fields : Map[String, String] = Map([])
  let primary = first == "SIMPLE"
  let required = if primary {
    ["SIMPLE", "BITPIX", "NAXIS"]
  } else {
    [
      "XTENSION", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "PCOUNT", "GCOUNT", "TFIELDS",
    ]
  }
  let start = r.pos
  while true {
    if r.data.length() - r.pos < 80 {
      raise InvalidData
    }
    // FITS keywords are left-justified. A blank keyword is a commentary
    // card; blanks inside a nonempty keyword are not padding.
    let key = r.chars(8).trim_end().to_owned()
    for c in key {
      match c {
        'A'..<='Z' | '0'..<='9' | '-' | '_' => ()
        _ => raise InvalidData
      }
    }
    let card = (r.pos - start - 8) / 80
    if card < required.length() && key != required[card] {
      raise InvalidData
    }
    let assign = r.chars(2)
    let raw = r.chars(70)
    let body = raw.trim().to_owned()
    if key == "END" {
      if assign != "  " || body != "" {
        raise InvalidData
      }
      while r.pos % 2880 != 0 {
        if r.data[r.pos] != 32 {
          raise InvalidData
        }
        r.pos += 1
      }
      break
    }
    let key = if primary { key } else { fits_column_key(key) }
    fits_check_structure(key, primary)
    // A reference frame in a different HDU does not define the MOC table.
    let ref_string = match key {
      "RADESYS"
      | "RADECSYS"
      | "RADE1"
      | "TREFPOS"
      | "TRPOS1"
      | "DATEREF"
      | "TCTYP1"
      | "TTYPE1"
      | "TIMEUNIT"
      | "TUNIT1"
      | "TCUNI1" => true
      _ => false
    }
    let ref_number = match key {
      "EQUINOX"
      | "EPOCH"
      | "EQUI1"
      | "JDREF"
      | "JDREFI"
      | "JDREFF"
      | "MJDREF"
      | "MJDREFI"
      | "MJDREFF"
      | "TIMEOFFS"
      | "TIMEZERO"
      | "TCRVL1"
      | "TCRPX1"
      | "TCROT1"
      | "TPC1_1"
      | "TCD1_1"
      | "TCDLT1" => true
      _ => false
    }
    let standard = match key {
      "SIMPLE"
      | "EXTEND"
      | "BITPIX"
      | "NAXIS"
      | "XTENSION"
      | "NAXIS1"
      | "NAXIS2"
      | "TFIELDS"
      | "GCOUNT"
      | "PCOUNT"
      | "TFORM1"
      | "TDIM1"
      | "MOCVERS"
      | "MOCDIM"
      | "ORDERING"
      | "MOCORD_S"
      | "MOCORD_T"
      | "TIMESYS"
      | "COORDSYS"
      | "TSCAL1"
      | "TZERO1"
      | "TNULL1" => true
      _ => false
    }
    if standard || (!primary && (ref_string || ref_number)) {
      if assign != "= " || fields.contains(key) {
        raise InvalidData
      }
      let quoted = body.has_prefix("'")
      let string_field = match key {
        "XTENSION"
        | "TFORM1"
        | "TDIM1"
        | "MOCVERS"
        | "MOCDIM"
        | "ORDERING"
        | "TIMESYS"
        | "COORDSYS" => true
        _ => ref_string
      }
      if quoted != string_field {
        raise InvalidData
      }
      let mut end = if quoted { 1 } else { 0 }
      while end < body.length() {
        let c = body.at(end).to_int()
        if quoted && c == 39 {
          // Two quotes inside a FITS string encode one literal quote.
          // Keep the pair opaque (e.g. an optional TFORM suffix).
          if end + 1 >= body.length() || body.at(end + 1).to_int() != 39 {
            break
          }
          end += 2
        } else if !quoted && c == 47 {
          break
        } else {
          end += 1
        }
      }
      if quoted &&
        (
          end == body.length() ||
          !(body[end + 1:].trim().is_empty() ||
          body[end + 1:].trim().has_prefix("/"))
        ) {
        raise InvalidData
      }
      let from = if quoted { 1 } else { 0 }
      // Only trailing spaces are insignificant inside a quoted value.
      let value = body[from:end].trim_end().to_owned()
      // FITS §§4.2, 4.4, 7.3.1: only mandatory cards are fixed-format.
      // TFORM1 is mandatory even though its position is not fixed.
      if card < required.length() || key == "TFORM1" {
        if quoted {
          if !raw.has_prefix("'") || (key == "XTENSION" && end != 9) {
            raise InvalidData
          }
        } else if value.length() > 20 ||
          !raw.has_prefix(String::make(20 - value.length(), ' ') + value) {
          raise InvalidData
        }
      }
      if key == "EXTEND" && value != "T" && value != "F" {
        raise InvalidData
      }
      fields[key] = value
    }
  }
  fields
}

///|
fn fits_field(
  h : Map[String, String],
  key : String,
) -> String raise HealpixError {
  match h.get(key) {
    Some(v) => v
    None => raise InvalidData
  }
}

///|
fn fits_num(
  h : Map[String, String],
  key : String,
  signed~ : Bool = false,
) -> Int32 raise HealpixError {
  let r : MocReader = { text: fits_field(h, key), pos: 0, }
  let negative = r.peek() == 45
  if negative || r.peek() == 43 {
    r.pos += 1
  }
  let n = r.number(false)
  if r.peek() != -1 || (negative && !signed && n != 0) {
    raise InvalidData
  }
  if negative {
    -n
  } else {
    n
  }
}

///|
/// FITS 4.0 section 7.3.1: rTa. The repeat count defaults to one;
/// the optional suffix after the type does not change storage width.
fn fits_scalar_width(form : String) -> Int32 raise HealpixError {
  let r : MocReader = { text: form, pos: 0, }
  if r.peek() >= 48 && r.peek() <= 57 && r.number(false) != 1 {
    raise InvalidData
  }
  match r.peek() {
    75 => 8 // K
    74 => 4 // J
    _ => raise InvalidData
  }
}

///|
/// FITS 4.0 section 7.3.2: unused array elements are undefined fill.
/// With a scalar TFORM1 every dimension must be one; no product is needed.
fn fits_scalar_shape(shape : String) -> Unit raise HealpixError {
  let r : MocReader = { text: shape, pos: 0, }
  r.expect(40) // (
  while true {
    r.space(false) |> ignore
    if r.number(false) != 1 {
      raise InvalidData
    }
    r.space(false) |> ignore
    if r.peek() != 44 { // ,
      break
    }
    r.pos += 1
  }
  r.expect(41) // )
  if r.peek() != -1 {
    raise InvalidData
  }
}

///|
/// Test FITS decimal metadata exactly, without rounding a non-identity
/// transform into one (or underflowing a nonzero offset to zero).
fn fits_identity_value(text : String, one~ : Bool) -> Bool {
  fits_decimal(text, if one { "1" } else { "" }, 1, false)
}

///|
// Significant digits omit leading/trailing zeroes. The decimal position is
// relative to the first significant digit; the empty sequence denotes zero.
#derive(Eq)
priv struct FitsNumber {
  digits : String
  places : Int32
  negative : Bool
}

///|
fn fits_number(text : String) -> FitsNumber? {
  let r : MocReader = { text, pos: 0, }
  let negative = r.peek() == 45
  if negative || r.peek() == 43 {
    r.pos += 1
  }
  let mut digits = 0
  let mut point = -1
  let mut start = -1
  let mut end = 0
  let buf = StringBuilder()
  while true {
    let c = r.peek()
    if c == 46 && point < 0 {
      point = digits
    } else if c >= 48 && c <= 57 {
      if c != 48 {
        if start < 0 {
          start = digits
        }
        end = digits + 1
      }
      buf.write_char(c.to_char().unwrap())
      digits += 1
    } else {
      break
    }
    r.pos += 1
  }
  if digits == 0 {
    return None
  }
  let mut exponent = 0
  if r.peek() == 69 || r.peek() == 68 {
    r.pos += 1
    let neg = r.peek() == 45
    if neg || r.peek() == 43 {
      r.pos += 1
    }
    let pos = r.pos
    while r.peek() >= 48 && r.peek() <= 57 {
      // Bound work to the card, never to its exponent. Reject overly
      // large nonzero exponents instead of comparing two saturated ones.
      if start >= 0 {
        if exponent > 9999999 {
          return None
        }
        exponent = exponent * 10 + r.peek() - 48
      }
      r.pos += 1
    }
    if pos == r.pos {
      return None
    }
    if neg {
      exponent = -exponent
    }
  }
  if r.peek() != -1 {
    return None
  }
  if start < 0 {
    return Some({ digits: "", places: 1, negative: false, })
  }
  let decimal = if point < 0 { digits } else { point }
  Some({
    digits: buf.to_string()[start:end].to_owned(),
    places: decimal + exponent - start,
    negative,
  })
}

///|
fn fits_decimal(
  text : String,
  significant : String,
  places : Int32,
  minus : Bool,
  syntax_only~ : Bool = false,
) -> Bool {
  match fits_number(text) {
    None => false
    Some(n) =>
      syntax_only ||
      (n.digits == significant && n.places == places && n.negative == minus)
  }
}

///|
// The sole time column has world coordinate (x-CRPIX)*s+CRVAL.
// Test s=1 and CRPIX=CRVAL exactly. A binary64 conversion can hide
// a whole tick. Each input fits one card (at most 70 decimal digits).
fn fits_unit_slope(pc : String, scale : String) -> Bool {
  guard fits_number(pc) is Some(a) else { return false }
  guard fits_number(scale) is Some(b) else { return false }
  let n = a.digits.length()
  let m = b.digits.length()
  if n == 0 || m == 0 || a.negative != b.negative {
    return false
  }
  let product = Array::make(n + m, 0)
  for i in 0..<n {
    for j in 0..<m {
      product[i + j + 1] += (a.digits.at(i).to_int() - 48) *
        (b.digits.at(j).to_int() - 48)
    }
  }
  for i = n + m - 1; i > 0; i = i - 1 {
    product[i - 1] += product[i] / 10
    product[i] %= 10
  }
  // After scaling, the only nonzero digit must be 1 in the units place.
  let unit = a.places + b.places - 1
  if unit < 0 || unit >= n + m {
    return false
  }
  for i in 0..<(n + m) {
    if product[i] != (if i == unit { 1 } else { 0 }) {
      return false
    }
  }
  true
}

///|
fn fits_reference(h : Map[String, String]) -> Bool {
  guard fits_number(h.get_or_default("TCRPX1", "0")) is Some(pixel) else {
    return false
  }
  fits_number(h.get_or_default("TCRVL1", "0")) == Some(pixel)
}

///|
// In a sky table an equinox without RADESYS defaults to FK4 or FK5,
// not ICRS (FITS 4.0 §8.3 and Table 22). In explicit ICRS the equinox
// has no effect. Ignore other HDUs and alternate WCS descriptions.
fn fits_moc_sky(h : Map[String, String]) -> Bool {
  let mut frame = false
  for key in ["RADESYS", "RADECSYS", "RADE1"] {
    if h.get(key) is Some(value) {
      if value != "ICRS" {
        return false
      }
      frame = true
    }
  }
  for key in ["EQUINOX", "EQUI1", "EPOCH"] {
    if h.get(key) is Some(v) &&
      (
        !frame ||
        !fits_decimal(v, "", 1, false, syntax_only=true) ||
        (v.has_prefix("-") && !fits_identity_value(v, one=false))
      ) {
      return false
    }
  }
  true
}

///|
// FITS 4.0 §9.2.2: a complete pair supersedes the single value; one
// part alone cannot override it. MJD takes precedence over JD, then ISO.
// Validate numeric syntax even in a shadowed keyword, without rounding.
fn fits_moc_epoch(h : Map[String, String], time_axis : Bool) -> Bool {
  for key in ["MJDREF", "MJDREFI", "MJDREFF", "JDREF", "JDREFI", "JDREFF"] {
    if h.get(key) is Some(v) {
      if !fits_decimal(v, "", 1, false, syntax_only=true) {
        return false
      }
      if (key == "MJDREFI" || key == "JDREFI") &&
        (v.contains(".") || v.contains("E") || v.contains("D")) {
        return false
      }
    }
  }
  if h.get("MJDREFI") is Some(whole) && h.get("MJDREFF") is Some(part) {
    return (
        fits_decimal(whole, "2400001", 7, true) &&
        fits_decimal(part, "5", 0, false)
      ) ||
      (fits_decimal(whole, "24", 7, true) && fits_decimal(part, "5", 0, true))
  }
  if h.get("MJDREF") is Some(v) {
    return fits_decimal(v, "24000005", 7, true)
  }
  // Neither a lone integer nor a lone fraction with its default partner
  // can denote -2400000.5 MJD.
  if h.contains("MJDREFI") || h.contains("MJDREFF") {
    return false
  }
  if h.get("JDREFI") is Some(whole) && h.get("JDREFF") is Some(part) {
    return fits_identity_value(whole, one=false) &&
      fits_identity_value(part, one=false)
  }
  if h.get("JDREF") is Some(v) {
    return fits_identity_value(v, one=false)
  }
  // Ordinary MOC integer ranges have their own fixed epoch. An explicit
  // FITS time axis instead defaults to MJD 0 (FITS 4.0 §9.2.2), not JD 0.
  !time_axis &&
  !h.contains("JDREFI") &&
  !h.contains("JDREFF") &&
  !h.contains("DATEREF")
}

///|
// A FITS coordinate type can specify a transformation after the first
// four columns (TIME-LOG, UTC--TAB, ...). The clock designator remains
// a time axis regardless of its padding, scale or algorithm.
fn fits_time_coordinate(value : String) -> Bool {
  let mut end = 0
  // FITS 4.0 section 9.2.1 allows scale realizations such as UTC(NIST)
  // and TT(BIPM08). The realization does not change the coordinate type.
  while end < value.length() && value.at(end) != '-' && value.at(end) != '(' {
    end += 1
  }
  match value[:end].trim().to_owned().to_upper() {
    "TIME"
    | "TCB"
    | "TCG"
    | "TDB"
    | "TT"
    | "TAI"
    | "UTC"
    | "UT1"
    | "GPS"
    | "LOCAL"
    | "IAT"
    | "ET"
    | "TDT"
    | "GMT"
    | "UT"
    | "UT0"
    | "UT2" => true
    _ => false
  }
}

///|
// TCB ticks count microseconds from JD 0 = MJD -2400000.5. Optional
// FITS timing metadata must not reinterpret the same integer endpoints.
fn fits_moc_clock(h : Map[String, String]) -> Bool {
  let scale = h.get_or_default("TCTYP1", "TIME")
  // Do not let an additional time axis reinterpret the MOC integer
  // stream. Its FITS defaults are seconds and TOPOCENTER, independent
  // of the TIMESYS scale (§§9.2.3, 9.3, 9.8.1). Column metadata wins.
  let time_axis = h.contains("TCTYP1") ||
    h.get_or_default("TTYPE1", "").to_upper() == "TIME"
  let origin = if time_axis { "TOPOCENTER" } else { "BARYCENTER" }
  // FITS 4.0, section 9.2.3, Table 31: TREFPOS and TRPOSn use only
  // the first three case-sensitive letters (BARYCENT, BARYCENTRE, ...).
  let position = h.get_or_default("TRPOS1", h.get_or_default("TREFPOS", origin))
  if !position.has_prefix("BAR") {
    return false
  }
  let unit = if time_axis { h.get_or_default("TIMEUNIT", "s") } else { "us" }
  let column_unit = h.get_or_default("TUNIT1", unit)
  // Only the legacy TIME designator is case-insensitive (§9.2.1).
  // FITS §8: CD includes the scale. Retained CDELT and CROTA are
  // legacy hints only in that case; still require numeric FITS values.
  let cd = h.contains("TCD1_1")
  let scale_step = h.get_or_default("TCDLT1", "1")
  let rotation = h.get_or_default("TCROT1", "0")
  if h.contains("TPC1_1") && (cd || h.contains("TCROT1")) {
    return false
  }
  if cd {
    if !fits_identity_value(h.get_or_default("TCD1_1", "1"), one=true) ||
      !fits_decimal(scale_step, "", 1, false, syntax_only=true) ||
      !fits_decimal(rotation, "", 1, false, syntax_only=true) {
      return false
    }
  } else if !fits_identity_value(rotation, one=false) ||
    !fits_unit_slope(h.get_or_default("TPC1_1", "1"), scale_step) {
    return false
  }
  if (scale.to_upper() != "TIME" && scale != "TCB") ||
    !fits_reference(h) ||
    h.get_or_default("TCUNI1", column_unit) != "us" ||
    h.get_or_default("TUNIT1", "us") != "us" {
    return false
  }
  for key in ["TIMEOFFS", "TIMEZERO"] {
    if h.get(key) is Some(v) && !fits_identity_value(v, one=false) {
      return false
    }
  }
  fits_moc_epoch(h, time_axis)
}

///|
fn FitsStream::word(r : FitsStream, width : Int32) -> Int64 {
  let mut n = 0L
  for i = 0; i < width; i = i + 1 {
    n = (n << 8) | r.data[r.pos].to_int().to_int64()
    r.pos += 1
  }
  n
}

///|
fn FitsStream::uniq(
  r : FitsStream,
  order : Int32,
  n : Int32,
  width : Int32,
  b : MocBudget,
) -> Moc2 raise HealpixError {
  let spans = []
  let mut last = 3L
  for i = 0; i < n; i = i + 1 {
    b.cell()
    let v = r.word(width)
    if v <= last || v >= 4611686018427387904L || (width == 4 && v > 2147483647L) {
      raise InvalidData
    }
    last = v
    let mut k = 0
    while v >= 16L << (2 * k) {
      k += 1
    }
    if k > order {
      raise InvalidData
    }
    let index = v - (4L << (2 * k))
    axis_add(spans, false, k, index, index, b)
  }
  axis_only(false, order, axis_normalize(spans))
}

///|
fn FitsStream::ranges(
  r : FitsStream,
  so : Int32,
  to : Int32,
  n : Int32,
  b : MocBudget,
) -> Moc2 raise HealpixError {
  if n % 2 != 0 {
    raise InvalidData
  }
  let both = so >= 0 && to >= 0
  let rows = []
  let mut times : Array[Span64] = []
  let mut sky : Array[Span64] = []
  for i = 0; i < n / 2; i = i + 1 {
    b.take(1)
    let x = r.word(8)
    let y = r.word(8)
    if (x < 0L) != (y < 0L) || (!both && x < 0L) {
      raise InvalidData
    }
    let time = so < 0 || x < 0L
    let lo = x & 9223372036854775807L
    let hi = y & 9223372036854775807L
    let unit = axis_unit(time, if time { to } else { so })
    if hi <= lo || hi > axis_end(time) || lo % unit != 0L || hi % unit != 0L {
      raise InvalidRange
    }
    if both && time && !sky.is_empty() {
      slice_group(rows, times, sky, b)
      sky = []
      times = []
    }
    if both && !time && times.is_empty() {
      raise InvalidData
    }
    let out = if time { times } else { sky }
    if !out.is_empty() && lo < out[out.length() - 1].hi {
      raise InvalidData
    }
    span_push(out, lo, hi)
  }
  if !both {
    return axis_only(so < 0, so.max(to), if so < 0 { times } else { sky })
  }
  slice_group(rows, times, sky, b)
  { so, time: to, rows, }
}

///|
/// A dedicated MOC file, not an arbitrary multi-extension FITS container.
pub fn Moc2::from_fits(
  data : Bytes,
  limits : MocLimits,
) -> Moc2 raise HealpixError {
  if data.length() > 4194304 {
    raise ResourceLimit
  }
  if data.length() % 2880 != 0 {
    raise InvalidData
  }
  let r : FitsStream = { data, pos: 0, }
  let p = r.header("SIMPLE")
  if fits_field(p, "SIMPLE") != "T" ||
    fits_num(p, "NAXIS") != 0 ||
    ![8, 16, 32, 64, -32, -64].contains(fits_num(p, "BITPIX", signed=true)) {
    raise InvalidData
  }
  let h = r.header("XTENSION")
  if fits_field(h, "XTENSION") != "BINTABLE" ||
    fits_num(h, "BITPIX") != 8 ||
    fits_num(h, "NAXIS") != 2 ||
    fits_num(h, "TFIELDS") != 1 ||
    fits_num(h, "PCOUNT") != 0 ||
    fits_num(h, "GCOUNT") != 1 ||
    fits_field(h, "MOCVERS") != "2.0" ||
    h.contains("TNULL1") ||
    !fits_identity_value(h.get_or_default("TZERO1", "0"), one=false) ||
    !fits_identity_value(h.get_or_default("TSCAL1", "1"), one=true) {
    raise InvalidData
  }
  let dim = fits_field(h, "MOCDIM")
  if dim != "SPACE" && dim != "TIME" && dim != "TIME.SPACE" {
    raise InvalidData
  }
  let so = if dim == "TIME" {
    -1
  } else {
    let o = fits_num(h, "MOCORD_S")
    axis_unit(false, o) |> ignore
    // MOC fixes the axis semantics. Do not let an optional FITS frame
    // or a column-specific override silently relabel the same integers.
    if fits_field(h, "COORDSYS") != "C" || !fits_moc_sky(h) {
      raise InvalidData
    }
    o
  }
  let to = if dim == "SPACE" {
    // A single spatial index column cannot double as a time coordinate.
    // Do not confuse generic observation timestamps with a column axis.
    if h.get_or_default("TTYPE1", "").to_upper() == "TIME" ||
      fits_time_coordinate(h.get_or_default("TCTYP1", "")) {
      raise InvalidData
    }
    -1
  } else {
    let o = fits_num(h, "MOCORD_T")
    axis_unit(true, o) |> ignore
    if fits_field(h, "TIMESYS") != "TCB" || !fits_moc_clock(h) {
      raise InvalidData
    }
    o
  }
  let width = fits_scalar_width(fits_field(h, "TFORM1"))
  if h.get("TDIM1") is Some(shape) {
    fits_scalar_shape(shape)
  }
  let n = fits_num(h, "NAXIS2")
  if fits_num(h, "NAXIS1") != width ||
    n > (data.length() - r.pos) / width ||
    (n * width + 2879) / 2880 * 2880 != data.length() - r.pos {
    raise InvalidData
  }
  let b = moc_budget(limits)
  let result = match fits_field(h, "ORDERING") {
    "NUNIQ" if to < 0 => r.uniq(so, n, width, b)
    "RANGE" if width == 8 => r.ranges(so, to, n, b)
    _ => raise InvalidData
  }
  while r.pos < data.length() {
    if data[r.pos] != 0 {
      raise InvalidData
    }
    r.pos += 1
  }
  result
}
