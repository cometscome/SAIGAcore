"""Generate the Japanese Markdown report from retained logs (standard library)."""
import json,sys
from pathlib import Path
from check_hmc import parse,check
here=Path(__file__).resolve().parent;r=here/'results';out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
data={k:parse(r/f'hmc-checks-final-{k}.txt') for k in ['2222','4444']}
default_chains={k:json.loads((r/f'chain-timing-{k}.json').read_text()) for k in data}
chains={k:json.loads((r/f'chain-timing-controlled-{k}.json').read_text()) for k in data}
for d in data.values():check(d,'fp64')
def table(headers,rows):
 return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(map(str,row))+' |' for row in rows])+'\n'
def sci(x):return f'{x:.3e}'
text='''# EnzymeによるLTKの自動微分とHMC：検証・性能レポート

実施日：2026年12月3日。対象：逐次CPU・Wilsonフェルミオン。

## 1. 結論

LTKのゲージ作用とフェルミオン逆二次形式作用からEnzymeで力を計算し、独立したAD版HMC実行プログラムを構築した。CGの反復には逆伝播しない。2^4格子で独立参照・全成分数値微分を検証し、2^4と4^4格子で元の解析的な力との一致、HMC軌道、可逆性、ハミルトニアン誤差の刻み幅依存性を確認した。

保存性の対象は作用S単独ではなくH=K+Sである。有限刻みのリープフロッグではHは厳密一定ではないが、刻み幅を半分にすると誤差が約1/4になることを確認した。元のLTKのSU(3)処理に単精度混入があり、元の精度の結果と、両方式に同一の倍精度修正を適用した結果を区別した。以下の主表は配布版の共通倍精度修正後の結果である。

## 2. 計算条件と実装

| 項目 | 条件 |
| --- | --- |
| 格子 | 2^4（16サイト）、4^4（256サイト） |
| 作用 | Wilsonゲージ＋Wilson擬フェルミオン逆二次形式 |
| パラメータ | beta=1.9、hopping=0.08、r=1、Csw=0、化学ポテンシャル0、異方性1 |
| 境界条件 | ゲージ周期、フェルミオン空間周期・時間反周期 |
| ソルバー | 元のLTK cg0による2回の因子方程式の解法、初期値ゼロ |
| 精度 | eps=1e-26（元のコードでは二乗絶対残差）；真の相対残差3種類が1e-12未満 |
| 積分 | リープフロッグ、軌道長0.2、比較刻み0.05 / 0.025 / 0.0125 |
| HMC比較 | 同一の初期配置と乱数初期化、4軌道、各8ステップ、毎軌道の運動量・擬フェルミオン更新 |
| 実行機 | AMD EPYC 9554、Linux x86_64、逐次実行、CPU固定なし |
| ツール | Flang/LLVM 21.1.8、Enzymeの固定コミット、最終ネイティブO2・ループ展開抑制 |

ソースを読んで実際の呼び出しを確認した。CMakeが選ぶソルバーはCGwithClover.fであり、wxvectのflag=2がW、flag=3がWの随伴である。Wの随伴とWを順に解くことでetaとchiを準備する。固定した擬フェルミオンphiに対する作用は次式である。

$$
S_f=\phi^\dagger (W^\dagger W)^{-1}\phi,\quad \chi=(W^\dagger W)^{-1}\phi,\quad \eta=W\chi.
$$

$$
\delta S_f=-2\,\mathrm{Re}\,[\eta^\dagger(\delta W)\chi].
$$

ADはB(U)=-2 Re[etaの随伴 W(U) chi]に適用し、この呼び出しのetaとchiを固定する。Bの値をHMCのエネルギーとして使わず、真のS_fを再計算する。これは数学的逆作用の1階微分を解の精度で近似する方式であり、途中で打ち切られたCGプログラム自体の微分ではない。

COMMONのゲージ状態を明示引数化し、モジュール作業配列を局所化し、allocatable関数結果を固定サイズに変更した。元のWilson演算の算術本体は固定コミットから抽出し、Dirac演算の微分式は手書きしていない。Flangの混在型に対するLLVM型メタデータ補助は数値IRを変えないこと、および未監査の型変換・外部呼び出しを拒否することを検証した。

4^4では、ADが生成する大きな配列のゼロ初期化がLLVM最適化で30万命令以上へ展開され、ビルドに時間を要した。ゲージ・スピノル作業配列とゼロ化したシャドウを呼び出し側から明示的に渡すことで解消した。これらの作業配列は微分対象のままである。この変更後のバイナリで以下の測定を行った。

## 3. 数値微分と独立参照

2^4では、元のWとWの随伴を、Pauli行列からガンマ行列を構成し境界を直接扱う独立ステンシルと比較した。随伴恒等式も検証した。独立密行列の直接消去法による作用は350.22180747798324、元のCGによる作用は350.2218074779832で、真の相対残差は3.477e-15だった。

| 検査 | 結果 |
| --- | --- |
| 固定ベクトル双線形の全1152実成分 | 最大スケール誤差3.460e-9、中央差分h=1e-5 |
| 逆作用の全1152実成分 | 最大スケール誤差2.180e-9、h=1e-4、毎摂動でCGを再実行 |
| 独立密行列による全場方向微分 | h=1e-4で3.093e-10 |
| 時間境界のSU(3)左接線、2生成子 | h=1e-4で1.583e-10および1.549e-10 |
| 非単位seed、既存勾配への2回加算 | 合格 |
| 元の場・保存ベクトル不変、上書きghost感度ゼロ | 合格 |
| CG反復上限1による非収束拒否 | 合格（ログのCG警告はこの意図的な負例） |

成分誤差はabs(FD-AD)/(1+abs(FD))、方向検査は分母1+abs(AD)のスケール誤差であり、ゼロ近傍の純粋相対誤差ではない。4^4でも独立W/W随伴、随伴恒等式と、毎回CGを解き直す全場方向差分を検査した。詳細なステップ別誤差はoperator-checksのログに収録した。4^4で全成分差分や密行列逆演算を行ったという意味ではない。

## 4. 力・HMC軌道・保存性

'''
rows=[]
for shape,d in data.items():
 rows.append([shape[0]+'^4',sci(max(x[1] for x in d['force'])),sci(max(x[4] for x in d['trajectory'])),sci(max(x[1] for x in d['reverse'])), ' / '.join(f'{v:.6f}' for v in d['ratios'][0])])
text+=table(['格子','力の最大絶対差','軌道状態の最大差','AD往復積分の最大差','エネルギー誤差比'],rows)
text+='\n状態差はリンク行列の複素成分と運動量成分の最大絶対差である。誤差比はh/h2、h2/h4の順。\n\n'
rows=[]
for shape,d in data.items():
 for h,n,da,db,error in d['trajectory']:rows.append([shape[0]+'^4',f'{h:g}',sci(da),sci(db)])
text+=table(['格子','刻み幅','delta H：解析的な力','delta H：ADの力'],rows)
text+='\n同じ乱数列による4軌道の採択・プラケットも比較した。\n\n'
rows=[]
for shape,c in chains.items():
 rows.append([shape[0]+'^4',str(c['accepted'].count('T'))+'/4',sci(c['max_abs_paired_difference']['delta_H']),sci(c['max_abs_paired_difference']['plaquette'])])
text+=table(['格子','両方式の採択','delta Hの最大差','プラケット最大差'],rows)
text+='''
今回の短い軌道では両方式とも全て採択された。非自明な棄却頻度、平衡化、物理量の長時間平均の一致を検証したものではない。

元の精度を維持した2^4の診断では、力の差は最大4.470e-8、往復誤差は約4.9e-5で、解析的な力でも同程度だった。su3_hmc.f内のCMPLX 41箇所をDCMPLXに変更し、gprojct内の暗黙REAL型detとpi定数を倍精度にした。この修正はAD版と比較版の両方に同一に適用する。上流ソースは保存し、ビルド用コピーのみ変更する。したがって主表の丸め誤差程度の一致は「完全に無変更のLTKバイナリとの一致」を意味しない。元の精度での診断ログも添付した。

## 5. 実行時間

主表は両方式ともMALLOC_TRIM_THRESHOLD_=-1、MALLOC_MMAP_THRESHOLD_=16777216を指定し、ヒープの保持条件をそろえた測定である。数式やソルバーは変更しない。ウォームアップ後の7試行の中央値を示す。力は1試行10回の平均、MDは8ステップの1軌道。比が1より大きいとAD版が遅い。両方式とも同じ初期状態、ソルバー精度、真の残差検査、共通のSU(3)倍精度修正を用いた。時間にはAD側の作業配列コピー・シャドウ初期化も含む。

'''
rows=[]
names=['ゲージ力','フェルミオン力（CG込み）','両方の力','8ステップMD']
for shape,d in data.items():
 for (kind,a,b,ratio),ranges in zip(d['timing'],d['timing_ranges']):
  rows.append([shape[0]+'^4',names[int(kind)-1],f'{a*1000:.4f}',f'{b*1000:.4f}',f'{ratio:.3f}'])
text+=table(['格子','計測対象','解析式 ms','AD ms','AD/解析式'],rows)
text+='\nMDの時間は初期化・擬フェルミオン更新・エネルギー計算・採択判定を含まない。その全処理とプロセス起動・ログ出力を含む4軌道実行も、各方式1回のウォームアップ後、測定順を交互にした7試行で比較した。\n\n'
rows=[]
for shape,c in chains.items():
 rows.append([shape[0]+'^4',f"{c['median_seconds']['original']*1000:.3f}",f"{c['median_seconds']['ad']*1000:.3f}",f"{c['AD_over_original']:.3f}"])
text+=table(['格子','4軌道全体：解析式 ms','4軌道全体：AD ms','AD/解析式'],rows)
text+='\n中央値だけでは変動幅が見えないため、7試行の最小～最大も記録する。\n\n'
rows=[]
for shape,d in data.items():
 for i,ranges in enumerate(d['timing_ranges']):
  rows.append([shape[0]+'^4',names[i],f'{ranges[0]*1000:.4f}–{ranges[1]*1000:.4f}',f'{ranges[2]*1000:.4f}–{ranges[3]*1000:.4f}'])
 c=chains[shape];a=c['range_seconds']['original'];b=c['range_seconds']['ad']
 rows.append([shape[0]+'^4','4軌道全体',f'{a[0]*1000:.3f}–{a[1]*1000:.3f}',f'{b[0]*1000:.3f}–{b[1]*1000:.3f}'])
text+=table(['格子','対象','解析式の範囲 ms','ADの範囲 ms'],rows)
text+='\n参考として、アロケータ既定設定での4軌道全体の中央値も示す。これは主表と異なるメモリ管理条件である。\n\n'
rows=[]
for shape,c in default_chains.items():
 rows.append([shape[0]+'^4',f"{c['median_seconds']['original']*1000:.3f}",f"{c['median_seconds']['ad']*1000:.3f}",f"{c['AD_over_original']:.3f}"])
text+=table(['格子','既定設定：解析式 ms','既定設定：AD ms','AD/解析式'],rows)
text+='''
2^4の診断計測では、既定設定の解析式版はuser約0.29秒・system約0.81秒・minor fault 435107回、AD版はuser約0.24秒・system約0.01秒・10624回だった。両版に上記ヒープ保持設定を適用すると解析式版は約0.23秒・651回、AD版は約0.24秒・1015回となった。独立プロセスの繰り返しと、同一プロセスで両方式をウォームアップする計測ではヒープ履歴も異なる。既定設定の見かけ上の大きな高速化を、ADの算術自体の高速化とは解釈しない。この診断値は1回の測定であり、主表は別途7試行した中央値である。

コンパイル時間はこれらの時間に含めない。初回依存環境構築やビルド時間の体系的な比較は行っていない。共有ホストでCPU固定・周波数固定も行っておらず、統計的な信頼区間ではない。固定サイズ配列と小格子の試作であり、本番大規模格子、MPI、GPUの性能を外挿できない。前処理IRはO1、ソルバー・解析的な力・ドライバはO2、生成ADを含むIRは最終O2で処理し、ネイティブ段階ではループ展開を抑制した。

## 6. SAIGA規約として整理した事項

1. 実装開始前に、選択されたビルド経路から物理量・随伴方向・固定する源・境界・隠れた状態・力の規格化を確認する。名称だけで推測しない。
2. ソルバーをADから外すには、対象の数学的演算に対する微分規則を明示する。任意のsolve出力や高階微分に同じstop-gradientを流用しない。
3. 真の作用と微分専用の関数を分離し、真の残差と非収束を検査する。摂動時は源を固定して解き直す。
4. COMMON、モジュール作業配列、allocatable、複素数と整数が混在する派生型、暗黙型とkindを言語固有の監査対象にする。元の演算を保持した表現変更も明記する。
5. バックエンドの型補助・作業領域変更には限定された適用範囲と失敗時の拒否を設け、独立参照、境界、seed、加算、状態保存を再検証する。
6. HMCは力だけでなく、軌道の一致、可逆性、Hの刻み幅依存性、採択を確認する。性能は同じ解精度で力・MD・HMC全体を分けて測る。

これらはSAIGAのアプリケーション統合仕様、逆二次形式プロファイル、Fortranバインディング文書、開発スキルへ反映した。一般のsolve VJP、MPI対応、非ゼロclover、高階微分、遅延reverse用の状態トークンは本実装の対応範囲ではない。

## 7. 配布と再現

ZIPには上流LTK一式、ADバインディング、独立したHMCドライバ、ビルドスクリプト、固定依存パッケージ一覧、規約、ログ、SHA256一覧を含める。コンパイラと実行バイナリは同梱しない。上流のGPLv3ライセンスを保持する。ZIPの展開先から既存の固定ツールチェーンを使って再コンパイル・実行を確認した。依存ツールの新規ネットワーク取得を含む全ホストでの構築は未検証である。

```bash
export SAIGA_FORTRAN_TOOLS=/absolute/path/to/fortran-tools
bash adapter/setup_toolchain.sh  # 初回のみ
bash build.sh
ulimit -s 65536
./build/ltk_hmc_original
./build/ltk_hmc_ad
```

4^4はLTK_SHAPE=4,4,4,4と別のLTK_FERMION_BUILDを指定してビルドする。設定・制約はZIPのREADMEを参照。生ログはadapter/results、ソース変換はprepare.pyとprecision.py、物理的な対応はphysics-audit.mdに記録した。

LTK固定コミット：d1cb032f7851f73f0e9a750ed5c6d258f5d621f0。
Enzyme固定コミット：6d31bfedec0202322bb29e7f3130817680bac66c。

参考：Nagai, Tomiya and Ohno, “Lattice Gauge Theory via LLVM-Level Automatic Differentiation”, arXiv:2602.20516, Supplement S3–S4。逆二次形式の境界規則の根拠として用いた。LTK/Fortranでの数値結果は本レポートの実行結果である。

- 論文：https://arxiv.org/abs/2602.20516
- LTK：https://github.com/cometscome/Lattice-Tool-Kit
- Enzyme：https://github.com/EnzymeAD/Enzyme
'''
(out/'report.md').write_text(text)
(out/'measurements.json').write_text(json.dumps({'hmc':data,'chains_controlled':chains,'chains_default':default_chains},indent=2)+'\n')
print(out/'report.md')
