"""Bidirectional MOC 2.0 interop. Optional: mocpy 0.21.0 and Astropy 8.0.2.

No external files are downloaded. Produce and consume actual FITS bytes in a
fresh temporary module, checking coverage and both orders on each side.
"""
import base64
import io
import json
import re
from pathlib import Path
import shutil
import subprocess
import tempfile

import astropy
from astropy.io import fits
import mocpy
from mocpy import MOC, TimeMOC, STMOC

CASES = [
    (MOC, '0/0-11 29/'),
    (MOC, '13/0 805306367'),
    (MOC, '14/2147483648 29/3458764513820540927'),
    (MOC, '29/9007199254740993 3458764513820540927'),
    (TimeMOC, '61/9007199254740993 4611686018427387903'),
    (TimeMOC, '0/0-1 61/'),
    (STMOC, 't61/1 s29/0-2 t61/3 s28/0 t60/2 61/6 s29/2 5'),
    (STMOC, 't61/4611686018427387903 s29/3458764513820540927'),
    (STMOC, 't60/1 s27/2 t61/ s29/'),
    (STMOC, 't61/1 3 5 s29/1 3 t61/7 s29/2'),
    (STMOC, 't61/1 s29/2 t61/3 s29/2-3'),
]


# Section 4.3.2: a trailing resolution belongs to a nonempty axis.
# This checks the writer's space-separated canonical subset independently
# of mocpy, which also accepts a separate empty metadata pair.
INDEX = r'[0-9]+(?:-[0-9]+)?'
GROUP = rf'[0-9]+/{INDEX}(?: {INDEX})*'
AXIS = rf'{GROUP}(?: {GROUP})*(?: [0-9]+/)?'
PAIR = rf't{AXIS} s{AXIS}'
STMOC_ASCII = re.compile(rf'{PAIR}(?: {PAIR})*')


def verify(tmp):
    root = Path(__file__).resolve().parents[1]
    for path in [root / 'moon.mod', root / 'moon.pkg', *root.glob('*.mbt')]:
        if not path.name.endswith('_test.mbt') and not path.name.endswith('_wbtest.mbt'):
            shutil.copyfile(path, tmp / path.name)
    cmd = tmp / 'probe'
    cmd.mkdir()
    (cmd / 'moon.pkg').write_text('import { "chenliyi-cly/moonhealpix" @hp, '
                                  '"moonbitlang/core/encoding/base64", }\n'
                                  'pkgtype(kind: "executable")\n', encoding='utf8')
    lines = ['fn main { try {', 'let l = @hp.MocLimits::default()']
    expected = []
    for kind, text in CASES:
        ref = kind.from_string(text)
        temporal = 'true' if kind is TimeMOC else 'false'
        for uniq in ([False, True] if kind is MOC else [False]):
            stream = io.BytesIO()
            hdus = ref.serialize(format='fits', v1_compatible=uniq)
            hdus.writeto(stream)
            # Explicit identity scaling is equivalent to the omitted defaults.
            # Compare coverage without converting 64-bit endpoints to floats.
            hdus[1].header['TSCAL1'] = 1.0
            hdus[1].header['TZERO1'] = 0.0
            explicit = io.BytesIO()
            hdus.writeto(explicit, output_verify='exception')
            scaled = base64.b64encode(explicit.getvalue()).decode('ascii')
            blob = base64.b64encode(stream.getvalue()).decode('ascii')
            ascii_input = json.dumps(ref.to_string())
            json_input = json.dumps(ref.to_string(format='json'))
            lines.extend(['{', f'let m = @hp.Moc2::from_fits(@base64.decode("{blob}"), l)',
                          f'assert_true(m.equals(@hp.Moc2::from_fits(@base64.decode("{scaled}"), l)))',
                          f'assert_true(m.equals(@hp.Moc2::from_ascii({ascii_input}, l, temporal={temporal})))',
                          f'assert_true(m.equals(@hp.Moc2::from_json({json_input}, l, temporal={temporal})))',
                          'println(m.to_ascii(l))', 'println(m.to_json(l))',
                          f'println(@base64.encode(m.to_fits(l, nuniq={str(uniq).lower()})[:]))', '};'])
            # Legacy empty trailers and the standard inline depths carry
            # identical RANGE pairs but mocpy distinguishes the local depths.
            # Pin the precise expected structure as well as both set differences.
            expected_text = (STMOC.from_string('t60/1 61/ s27/2 29/')
                             if text == 't60/1 s27/2 t61/ s29/' else ref)
            expected.append((kind, ref, uniq, expected_text))
    lines.append('} catch { e => abort("probe failed: \\{e}") } }')
    (cmd / 'main.mbt').write_text('\n'.join(lines), encoding='utf8')
    output = subprocess.check_output(['moon', 'run', 'probe', '--target', 'js', '--deny-warn'],
                                     cwd=tmp, timeout=120, encoding='utf8').splitlines()
    assert len(output) == 3 * len(expected)
    for i, (kind, ref, uniq, expected_text) in enumerate(expected):
        ascii_out, json_out, raw = output[i * 3:i * 3 + 3]
        if kind is TimeMOC:  # mocpy's typed 1-D readers expect an untagged axis.
            assert ascii_out.startswith('t')
            ascii_out = ascii_out[1:]
            json_out = json.dumps(json.loads(json_out)['t'])
        if kind is STMOC:
            assert STMOC_ASCII.fullmatch(ascii_out), (i, ascii_out)
        path = tmp / 'exchange.fits'
        path.write_bytes(base64.b64decode(raw, validate=True))
        with fits.open(path) as hdus:
            hdus.verify('exception')
            assert hdus[1].header['ORDERING'] == ('NUNIQ' if uniq else 'RANGE')
            emitted = hdus[1].data[hdus[1].columns.names[0]].tolist()
            assert hdus[1].header["MOCVERS"] == "2.0"
        for label, result in zip(('ascii', 'json'), (kind.from_string(ascii_out), kind.from_string(json_out, format='json'))):
            assert result.max_order == ref.max_order, (i, label, result.max_order, ref.max_order)
            assert result == expected_text, (i, label, result.to_string(), expected_text.to_string())
            if kind is STMOC:
                assert result.difference(ref).is_empty() and ref.difference(result).is_empty()
                table = result.serialize(format='fits')[1]
                assert table.data.field(0).tolist() == emitted, (i, label, 'FITS range mismatch')
        # STMOC FITS text can preserve an empty local maximum-order marker,
        # which changes mocpy's structural __eq__ despite identical standard
        # flagged RANGE rows and global MOCORD_S/MOCORD_T. Compare the actual
        # standardized encoded coverage rather than that implementation detail.
        result = kind.from_fits(str(path))
        assert result.max_order == ref.max_order, (i, 'fits', result.max_order, ref.max_order)
        reference_path = tmp / 'reference.fits'
        ref.serialize(format='fits', v1_compatible=uniq).writeto(reference_path, overwrite=True)
        with fits.open(reference_path) as hdus:
            hdus.verify('exception')
            reference = hdus[1].data[hdus[1].columns.names[0]].tolist()
        assert emitted == reference, (i, 'FITS encoded coverage mismatch', emitted, reference)
        assert result == kind.from_fits(str(reference_path)), (i, 'FITS reader disagreement')
        if kind is not STMOC:
            assert result == ref, (i, 'FITS', result, ref)
        print(kind.__name__, ref.max_order, 'NUNIQ' if uniq else 'RANGE', 'OK')
    print(f'{len(expected)} bidirectional cases, mocpy {mocpy.__version__}, astropy {astropy.__version__}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    with tempfile.TemporaryDirectory(prefix='moc2-') as directory:
        verify(Path(directory))
