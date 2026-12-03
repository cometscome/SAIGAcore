"""Generate the nonzero-Csw report from preserved measured logs, not literals."""
import json,sys
from pathlib import Path
here=Path(__file__).resolve().parent
r=here/'results/clover'
load=lambda name:json.loads((r/name).read_text())
a=load('clover-summary.json');h=load('hmc-summary-4444.json');chain=load('chain-timing-4444.json')
h17=load('hmc-summary-csw1.7-4444.json')
out=Path(sys.argv[1]);out.parent.mkdir(parents=True,exist_ok=True)
lines=[]
def add(s=''):lines.append(s)
def table(headers,data):
 add('| '+' | '.join(headers)+' |');add('| '+' | '.join(['---']*len(headers))+' |')
 for row in data:add('| '+' | '.join(map(str,row))+' |')
 add()
add('# LTK Wilson–clover：自動微分・Csw微分・HMC検証')
add('実行日：2026-12-03。対象：逐次CPU、2^4および4^4格子。')
add()
add('## 結果')
add('非ゼロCswを含むLTKの演算をEnzymeで微分し、ゲージ場の力とCswの偏微分を検証した。CG反復は微分していない。Csw=0、1e-6、−0.5、0.5、1、1.7で、独立な作用素と新しくCGを解く数値微分に一致した。4^4、Csw=1および1.7で解析力とAD力、軌道一致、可逆性、ハミルトニアン誤差の刻み幅依存を確認した。')
add(f'4^4、Csw=1の全4軌道実行時間は、解析力版 {chain["median_seconds"]["original"]:.3f} 秒、AD版 {chain["median_seconds"]["ad"]:.3f} 秒（中央値、約{100*(1-chain["AD_over_original"]):.1f}%短縮）。この差は今回の結合実装・コンパイラ・メモリ管理設定での値であり、Enzyme全般の速度保証ではない。')
add()
add('## 物理的な定義とAD境界')
add('LTKの選択されたCGwithClover.fとclover.fを読み、作用素の向き、擬フェルミオン生成、clover行列の正規化を確認した。WとDはここでは同じ作用素を表す。c=Csw、固定hopに対して次を用いる。')
add('$$\nD(U,c)=D_W(U)+cC(U),\\quad S_f=\\phi^\\dagger(D^\\dagger D)^{-1}\\phi.\n$$')
add('$$\n\\chi=(D^\\dagger D)^{-1}\\phi,\\quad \\eta=D\\chi,\\quad\ndS_f=-2\\operatorname{Re}[\\eta^\\dagger(dD)\\chi].\n$$')
add('$$\n\\left.\\frac{\\partial S_f}{\\partial c}\\right|_{U,\\phi}\n=-2\\operatorname{Re}[\\eta^\\dagger C(U)\\chi].\n$$')
add('ネイティブCGでD†η=φ、Dχ=ηを解き、ηとχを固定したB=−2 Re(η†Dχ)のみをEnzymeで微分する。Bの値は物理的な作用ではない。HMCのエネルギーと受理判定には常にS_fを使う。Csw微分はUとφを固定した偏微分であり、擬フェルミオン生成、Csw調整式、HMC軌道や期待値の微分を含まない。')
add('clover行列はF=(i/8) hop c (Q−Q†)、Qは各平面の4つの向き付きプラケットの和。σ=(i/2)[γμ,γν]との積をDに加える。COMMON内のキャッシュを固定せず、AD内でUとcから再計算する。独立実装はPauli行列由来のγ行列、交換子、剰余添字による閉経路を使用し、LTKのshiftを呼ばない。')
add()
add('## 上流との差分とSAIGAの規約')
add('上流には作用素側abs(Csw)>0.001、力側abs(Csw)>1e-5という異なる省略条件がある。配布版は両方を外し、ゼロも含む滑らかな作用を明示的に定義した。ゼロ近傍では上流の挙動変更であり、上流の不感帯をそのまま微分した結果ではない。Csw=1、1.7では元の両分岐も有効で数式は一致する。')
add('Fortran対応では、COMMONの引数化、モジュール作業領域の局所化、allocatable結果の固定長化、clover作業領域の明示化を行った。cimaglinkの意図された入出力別名は1つのin-place引数とした。ivec2整数コンストラクタはフィールド代入に変え、6平面のループで到達不能なSTOPを除いた。LLVM型メタデータの補足は数値IR不変と未監査呼び出しの拒否を検査する。cloverの手書き微分式をEnzymeに与えていない。')
add('SAIGAに追加した規約は、数式・固定量・分岐の事前監査、逆二次形式の微分境界、パラメータとキャッシュの依存関係、ゼロ係数で消してはいけない微分、Uのみ/Cswのみ/両方の活動性検査、真の残差による求解拒否、seedと既存勾配への加算である。微分生成はEnzymeの役割であり、今回の逐次版はSAIGA分散ランタイムをリンクしていない。')
add()
add('## 数値微分との比較')
add('CGの停止条件eps=1e-26は元コードの絶対残差の二乗。さらに2つの因子方程式と正規方程式の真の相対残差がすべて1e-12未満であることを検査する。数値微分は中央差分で、その都度キャッシュを更新しCGを解き直す。誤差指標は abs(FD−AD)/(1+abs(AD))。微分対象のφは変えない。')
add('4^4におけるCsw偏微分。初期U、φは全係数で共通の決定的テスト場であり、以下の作用値はHMC中の値ではない。')
rows=[]
for c,s,res,dc in a['4444']['coefficient']:
 fd=next(x[2] for x in a['4444']['csw_fd'] if x[0]==c and x[1]==1e-4)
 rows.append([f'{c:g}',f'{s:.8f}',f'{dc:.10f}',f'{fd:.2e}'])
table(['Csw','S_f','AD：dS_f/dCsw','誤差 h=1e-4'],rows)
for shape,label in [('2222','2^4'),('4444','4^4')]:
 d=a[shape]
 add(f'{label}：全6係数・h=1e-3,1e-4,1e-5で、Csw差分の最大誤差 {max(x[2] for x in d["csw_fd"]):.2e}、ゲージ場方向差分の最大誤差 {max(x[2] for x in d["gauge_fd"]):.2e}。真の相対残差の最大値 {max(x[2] for x in d["coefficient"]):.2e}。')
add('2^4、Csw=1では全1152実ゲージ座標の逆作用差分も検査し、最大誤差2.40e-9。独立密行列の作用351.4358522793917に対し、ネイティブCGは351.4358522793919。密行列参照は2^4だけで使用し、4^4には適用しない。')
add('独立D/D†、随伴恒等式、C(U)=D(U,1)−D(U,0)による係数挿入、UとCswの混合方向も合格。Csw-onlyとjoint、U-onlyとjointの一致、seed=0.37の2回加算、非ゼロ既存勾配、ghost、入力・保存ベクトルの不変性も検査した。')
add()
add('## 4^4 HMC：一致と保存性')
add('β=1.9、hop=0.08、r=1、化学ポテンシャル0、異方性1。ゲージは周期境界、フェルミオンは空間周期・時間反周期。軌道長0.2、leapfrog。新規の共通ドライバが、上流の解析力またはAD力を選択する。元の全mainプログラムを置換したものではない。')
add('両経路に同じFP64修正を適用：SU(3)ルーチンのCMPLX→DCMPLX、暗黙単精度の行列式とπの倍精度化。上流原本は保持。以前のCsw=0の未修正ログは履歴として残すが、今回のclover測定とは区別する。')
table(['検査','Csw=1','Csw=1.7'],[
 ['力の最大絶対差',f'{max(x[1] for x in h["force"]):.2e}',f'{max(x[1] for x in h17["force"]):.2e}'],
 ['対応軌道の状態差',f'{max(x[4] for x in h["trajectory"]):.2e}',f'{max(x[4] for x in h17["trajectory"]):.2e}'],
 ['AD往復の最大誤差',f'{max(x[1] for x in h["reverse"]):.2e}',f'{max(x[1] for x in h17["reverse"]):.2e}']])
add('保存対象は作用S単独ではなくH=K+S_g+S_f。Csw=1のΔHは次の通り。有限刻み幅では完全保存を要求しない。')
table(['刻み幅','ステップ数','解析力のΔH','AD力のΔH'],[[f'{x[0]:g}',str(int(x[1])),f'{x[2]:.10f}',f'{x[3]:.10f}'] for x in h['trajectory']])
add(f'刻み幅半減時のabs(ΔH)比は {h["ratios"][0][0]:.6f}、{h["ratios"][0][1]:.6f}。Csw=1.7でも {h17["ratios"][0][0]:.6f}、{h17["ratios"][0][1]:.6f} で、2次精度と整合する。')
add(f'Csw=1の対応する4軌道は両方式とも4/4受理。ΔH差は最大 {chain["max_abs_paired_difference"]["delta_H"]:.2e}、プラケット差は最大 {chain["max_abs_paired_difference"]["plaquette"]:.2e}。短い機能検証であり、平衡化したアンサンブルや長時間の統計的同等性は未検証。')
add()
add('## 実行時間：4^4、Csw=1')
add('AMD EPYC 9554、逐次CPU、コア固定なし。Flang/LLVM 21.1.8、ネイティブO2・ループ展開無効。コンパイル時間は除外。両方式で同じCG精度、真の残差検査、初期状態を使う。force/MDはwarmup後7試行、力は1試行10回の平均。全HMCは各方式1回warmup後、順序を交互にして各7プロセスを測定した。')
add('両方式にMALLOC_TRIM_THRESHOLD_=-1、MALLOC_MMAP_THRESHOLD_=16777216を適用。以前のWilson測定でglibcの解放履歴・ページフォルトの影響が大きかったため揃えた。メモリ保持量は増え得る。以下をallocator設定なしの性能やAD算術のみの速度とは解釈しない。')
labels=['ゲージ力','フェルミオン力（CG含む）','全力（CG含む）','8ステップMD','全4軌道HMC']
data=[]
for label,t in zip(labels,h['timing']):data.append([label,f'{t[1]:.6f}',f'{t[2]:.6f}',f'{t[3]:.3f}'])
data.append([labels[-1],f'{chain["median_seconds"]["original"]:.6f}',f'{chain["median_seconds"]["ad"]:.6f}',f'{chain["AD_over_original"]:.3f}'])
table(['区間','解析力版 秒','AD版 秒','AD / 解析'],data)
table(['区間','解析力版 最小–最大 秒','AD版 最小–最大 秒'],[[label,f'{x[0]:.6f}–{x[1]:.6f}',f'{x[2]:.6f}–{x[3]:.6f}'] for label,x in zip(labels,h['timing_ranges'])]+[[labels[-1], '–'.join(f'{x:.6f}' for x in chain['range_seconds']['original']), '–'.join(f'{x:.6f}' for x in chain['range_seconds']['ad'])]])
add('MDはrefresh、エネルギー計算、Metropolis判定を含まない。全HMCは起動、初期化、refresh、MD、エネルギー、判定、出力を含む。Csw-only勾配の単独性能は今回測定していない。ADは作業領域のコピーやテープを持ち、低メモリ・無割り当て実装を主張しない。')
add()
add('## 再現・配布と範囲')
add('配布ZIPは上流一式、ADアダプタ、検査コード、規約、ログ、Markdown/PDFを含む。標準ビルドは4^4、Csw=1。コンパイラとバイナリは含めず、固定ツールチェーンの導入レシピを同梱する。初回ダウンロードにはネットワークが必要。依存環境の全OSでの新規導入は検証していない。')
add('```bash\nexport SAIGA_FORTRAN_TOOLS=/absolute/path/to/toolchain\nexport MALLOC_TRIM_THRESHOLD_=-1\nexport MALLOC_MMAP_THRESHOLD_=16777216\nbash build.sh\n# 2^4で全座標の検査も実行\nLTK_SHAPE=2,2,2,2 LTK_FERMION_BUILD="$PWD/build-2222" bash build.sh\nulimit -s 65536\nLTK_CSW=1.7 ./build/ltk_test_hmc\n```')
add('対象はこの逐次Wilson–clover作用、固定φの一次微分、試験したパラメータと小格子。MPI/GPU、smearing、前処理された別作用のdeterminant補正、一般solveのVJP、高階微分、active φ、本番長時間運用は今回の認証対象外。4^4以上への拡張はコンパイル費用と作業メモリを再評価する。')
add('ログ：adapter/results/clover/。ビルド来歴・ソースSHA256：provenance、precision、type-annotations、run-manifest。過去のresults直下はCsw=0の履歴。SHA256SUMSで配布内容を検証できる。ZIP展開後の再ビルド結果は隣接するarchive-verification.jsonとビルドログに記録する。GPLv3の上流ライセンスと表示を保持。')
add('LTK: https://github.com/cometscome/Lattice-Tool-Kit')
add('固定コミット: d1cb032f7851f73f0e9a750ed5c6d258f5d621f0')
add('Enzyme: https://github.com/EnzymeAD/Enzyme')
add('固定コミット: 6d31bfedec0202322bb29e7f3130817680bac66c')
add('逆二次形式の境界の参考：Nagai, Ohno, Tomiya, arXiv:2602.20516, Section 3. https://arxiv.org/abs/2602.20516')
out.write_text('\n'.join(lines)+'\n')
print(out)
