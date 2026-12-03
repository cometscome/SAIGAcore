#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$here/../.." && pwd)
out=${1:?Usage: package.sh OUTPUT_DIRECTORY}
ltk=${LTK_SOURCE:-/tmp/saiga-ltk-feasibility}
mkdir -p "$out"
out=$(cd "$out" && pwd)
root="$out/ltk-ad-source"
[[ ! -e "$root" ]] || { echo "Refusing to overwrite $root" >&2; exit 1; }
mkdir -p "$root/upstream" "$root/adapter" "$root/contracts"
git -C "$ltk" archive d1cb032f7851f73f0e9a750ed5c6d258f5d621f0 | tar -x -C "$root/upstream"
python3 - "$here" "$root/adapter" <<'PY'
import shutil,sys
from pathlib import Path
src,dst=map(Path,sys.argv[1:])
for p in src.iterdir():
 if p.name.startswith('build') and p.is_dir() or p.name in ['__pycache__','.gitignore']:continue
 if p.is_dir():shutil.copytree(p,dst/p.name)
 else:shutil.copy2(p,dst/p.name)
p=dst/'README.md';s=p.read_text().replace('../../spec/profiles/inverse-quadratic-solve-v0.md','../contracts/inverse-quadratic-solve-v0.md');p.write_text(s)
PY
cp "$repo/spec/profiles/inverse-quadratic-solve-v0.md" "$repo/spec/bindings/fortran-enzyme.md" "$root/contracts/"
cp "$root/upstream/LICENSE" "$root/LICENSE"
cat > "$root/build.sh" <<'BUILD'
#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export LTK_SOURCE="$root/upstream"
export LTK_FERMION_BUILD=${LTK_FERMION_BUILD:-$root/build}
export LTK_SHAPE=${LTK_SHAPE:-4,4,4,4}
export LTK_CSW=${LTK_CSW:-1}
: "${SAIGA_FORTRAN_TOOLS:?Set SAIGA_FORTRAN_TOOLS to your pinned LLVM/Enzyme installation}"
bash "$root/adapter/build_hmc.sh"
if [[ ${LTK_SHAPE:-2,2,2,2} == 2,2,2,2 ]]; then
 fc="$SAIGA_FORTRAN_TOOLS/llvm/bin/flang"
 cd "$LTK_FERMION_BUILD"
 "$fc" -O2 -fno-unroll-loops -I source/MODULE -I . -I "$SAIGA_FORTRAN_TOOLS/enzyme-build/modules" -c "$root/adapter/test_fermion.f90" -o test.o
 "$fc" differentiated.o solver.o reference.o test.o -o test_fermion
 ulimit -s 65536
 ./test_fermion > fermion-checks.txt
 cat fermion-checks.txt
fi
BUILD
cat > "$root/README.md" <<'README'
# Enzymeによる力を使うLTK（検証用配布版）

対象はWilson–cloverフェルミオン、可変Csw、逐次CPU版です。
標準は4^4格子・Csw=1で、ゲージ場とCswの微分を検証します。LTKの全機能をAD化した版ではありません。
上流の全ソースは `upstream/`、AD境界・HMCドライバと検証は `adapter/` にあります。
元の数式からCGを除外する規約とFortran対応事項は `contracts/` を参照してください。

## コンパイルと実行

Linux x86_64、Bash、Python 3、git、CMake、C++コンパイラ、micromambaが必要です。
初回のみ、LLVM/FlangとEnzymeを取得して構築します（ネットワーク接続が必要）。

```bash
export SAIGA_FORTRAN_TOOLS="$PWD/toolchain"
bash adapter/setup_toolchain.sh
export MALLOC_TRIM_THRESHOLD_=-1
export MALLOC_MMAP_THRESHOLD_=16777216
bash build.sh
ulimit -s 65536
./build/ltk_hmc_original
./build/ltk_hmc_ad
```

既存の検証済みツールチェーンがあれば、その絶対パスを指定して `bash build.sh` から開始できます。
実行結果は `build/hmc-checks.txt`、`build/hmc-original.txt`、`build/hmc-ad.txt`、
`build/clover-checks.txt` に保存されます。比較版も同じ新規ドライバでLTKの解析的な力を呼びます。

```bash
LTK_SHAPE=2,2,2,2 LTK_FERMION_BUILD="$PWD/build-2222" bash build.sh
LTK_CSW=1.7 ./build/ltk_test_hmc
LTK_HMC_PRECISION=original LTK_FERMION_BUILD="$PWD/build-raw" bash build.sh
```

標準ではSU(3)関連の単精度混入を両方式とも同じように修正します。
`original` はこの修正前の比較です。修正はステージしたソースに限定され、上流ソースは保持します。
2^4ビルドでは全1152実座標の微分検査も行い、fermion-checks.txtに保存します。
Csw以外の物理パラメータは固定の検証用ドライバです。変更前に `adapter/physics-audit.md` を確認してください。

同梱するレポートは `report.md` と `report.pdf`、今回の測定ログは `adapter/results/clover/` です。
Csw微分はUと擬フェルミオンphiを固定した偏微分です。CG反復はAD領域外です。
ゼロ近傍でも滑らかな作用を定義するため、上流の小Csw省略分岐を外しています。
Csw=1、1.7では上流と同じ数式です。詳細は物理監査とレポートを参照してください。
短い実行の一致は確認していますが、平衡化した物理量や本番長時間計算の検証ではありません。
コンパイラ自体と実行バイナリはZIPに含めていません。初回依存環境構築の全OS互換性は未検証です。

## 来歴とライセンス

LTK: https://github.com/cometscome/Lattice-Tool-Kit
固定コミット: d1cb032f7851f73f0e9a750ed5c6d258f5d621f0
Enzyme: https://github.com/EnzymeAD/Enzyme
固定コミット: 6d31bfedec0202322bb29e7f3130817680bac66c
配布日: 2026-12-03。上流GPLv3ライセンスと著作権表示は `LICENSE` と `upstream/` に保持しています。
本配布物はLTKとその変更・追加ソースを含むGPLv3の研究用配布物です。
変更点は `adapter/physics-audit.md`、`prepare.py`、`precision.py` に記録しています。
SHA256SUMSで配布ファイルの同一性を確認できます。
README
for f in report.md report.pdf; do
 if [[ -f "$out/$f" ]]; then cp "$out/$f" "$root/$f"; fi
done
python3 - "$root" "$out/ltk-ad-source.zip" <<'PY'
import hashlib,sys,zipfile
from pathlib import Path
root,archive=map(Path,sys.argv[1:])
manifest=''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.relative_to(root))+'\n' for p in sorted(root.rglob('*')) if p.is_file())
(root/'SHA256SUMS').write_text(manifest)
with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
 for p in sorted(root.rglob('*')):
  if p.is_file():z.write(p,Path(root.name)/p.relative_to(root))
print(archive)
print('SHA256',hashlib.sha256(archive.read_bytes()).hexdigest())
PY
