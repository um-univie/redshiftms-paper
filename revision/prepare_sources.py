"""Rebuild isolated revision sources; refuses to overwrite an existing build root."""
from pathlib import Path
import argparse,shutil,subprocess
p=argparse.ArgumentParser();p.add_argument('new_root',type=Path);a=p.parse_args()
assert str(a.new_root.resolve()).startswith('/scr/kaldra/muhlir/')
a.new_root.mkdir(parents=True,exist_ok=False)
old=Path('/scr/kaldra/muhlir/projects_old/oxidems');src=a.new_root/'src';src.mkdir()
shutil.copytree(old/'baseline-427eb43/source',src/'oxidems')
cli=src/'redshiftms';cli.mkdir()
for f in ['Cargo.toml','Cargo.lock','src/main.rs']:
    (cli/f).parent.mkdir(parents=True,exist_ok=True);shutil.copy2(old/'redshiftms'/f,cli/f)
p=cli/'Cargo.toml';p.write_text(p.read_text().replace('oxidems_lib = { git = "https://github.com/um-univie/OxideMS", branch = "main" }','oxidems_lib = { path = "../oxidems" }'))
subprocess.run(['patch',str(cli/'src/main.rs'),str(Path(__file__).with_name('cli_stage_timing.patch').resolve())],check=True)
h=src/'revision-harness';(h/'src').mkdir(parents=True)
(h/'Cargo.toml').write_text('[package]\nname="revision-harness"\nversion="0.1.0"\nedition="2024"\n[dependencies]\noxidems_lib={path="../oxidems"}\n[profile.release]\nopt-level=3\nstrip=true\ncodegen-units=1\nlto="fat"\n')
shutil.copy2(Path(__file__).with_name('ablation.rs'),h/'src/main.rs');shutil.copy2(cli/'Cargo.lock',h/'Cargo.lock')
print('Prepared sources. Cargo resolves only the local root/path package changes on first build; preserve the resulting locks and build --locked thereafter.')
