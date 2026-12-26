"""Regression checks for the same README rendered by GitHub and MoonCakes."""
import re
import unittest
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / 'README.md').read_text(encoding='utf8')


class ReadmeTests(unittest.TestCase):
    def test_package_links_resolve_to_visible_files(self):
        # MoonCakes serves individual files, not a directory index; hidden
        # files such as .github/workflows are absent from the source package.
        for link in re.findall(r'\]\(([^)]+)\)', README):
            url = urlsplit(link)
            if url.scheme or not url.path:
                continue
            with self.subTest(link=link):
                path = Path(unquote(url.path))
                self.assertFalse(path.is_absolute())
                self.assertFalse(any(part.startswith('.') for part in path.parts))
                self.assertTrue((ROOT / path).is_file())

    def test_install_command_and_ci_link(self):
        mod = (ROOT / 'moon.mod').read_text(encoding='utf8')
        name, version, repo = [re.search(rf'^{key} = "([^"]+)"', mod, re.M)[1]
                               for key in ('name', 'version', 'repository')]
        self.assertIn(f'moon add {name}@{version}\n', README)
        self.assertIn(f']({repo}/blob/main/.github/workflows/verify.yml)', README)
