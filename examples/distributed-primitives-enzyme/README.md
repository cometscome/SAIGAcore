# Generic distributed primitives with Enzyme

This example exercises ordinary numerical functions with injected communication
operations, custom field adapters, fixed metadata, and explicit output seeds.
The launcher covers eight synthetic cases on 1, 2 and 4 MPI ranks. No external
application package is required.

詳しくは[境界仕様010](../../spec/010-kernel-boundary.md)を参照。

## 実行の流れ

```julia
using Enzyme
using MPI
using SAIGA

runtime = SAIGA.prepare(MPI.COMM_WORLD)
plans = (
    halo = SAIGA.prepare(runtime, SAIGA.PeriodicHalo1D()),
    objective_sum = SAIGA.prepare(runtime, SAIGA.AllreduceSum()),
)
operations = (
    exchange = SAIGA.ExchangeOperation(plans.halo),
    reduce = SAIGA.AllreduceSumOperation(plans.objective_sum),
)

objective_output = SAIGA.output(
    Enzyme.Active,
    SAIGA.SingleReplicated(; seed_rank=0),
)
```

application関数は、局所数式の間で必要な操作を呼ぶ。SAIGAをimportする必要はない。

```julia
function objective!(operations, work, input, alpha)
    UserDefinedField.make_work!(work, input, alpha)
    operations.exchange(work)
    local_value = UserDefinedField.local_objective(work)
    return operations.reduce(local_value)
end
```

微分対象とownershipは呼出時に指定する。

```julia
gradients, value = SAIGA.autodiff(
    runtime,
    objective!,
    objective_output,
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.workspace(Enzyme.Duplicated(work, dwork)),
    SAIGA.partitioned(Enzyme.Duplicated(input, dinput)),
    SAIGA.replicated(Enzyme.Active(alpha)),
)
```

Enzymeは局所ループとin-place mutationを微分する。SAIGAがEnzyme ruleを持つのは
分散primitiveとそのcallableである。callableのruleは既存の`exchange!` / `global_sum`
ruleへ委譲し、通信随伴の数式やseed処理を重複実装しない。

`AllreduceSum`自身のreverseは、途中のreduction結果が全rankで利用される場合にも
合成できるよう、到着したcotangentをAllreduceする。最終目的関数のunit seedを一つ
だけ置く処理はprimitiveから分離され、`SingleReplicated`を受け取ったAD driverが
Enzymeのsplit reverseへrank別seedを渡す。

haloの通信経路とdestination更新は別に指定できる。既定値は
`ghost = received`であり、`ghost += received`には次を使う。

```julia
accumulating_halo = SAIGA.prepare(
    runtime,
    SAIGA.PeriodicHalo1D(update=SAIGA.AccumulateDestination()),
)
```

reverseでは両者ともghost cotangentをownerへ加算する。ただしoverwriteは古いghostへの
依存がないためghost shadowをzeroにし、accumulateはidentity経路を持つため保持する。

## 独自型と接続コード

この例の`MiniField`は意図的に`AbstractArray`を継承していない。

```text
src/UserDefinedField.jl
    独自型 + make_work! + local_objective
    SAIGA、MPI、Enzymeをimportしない

src/UserDefinedFieldSAIGAAdapter.jl
    shadow生成/zero初期化
    owned boundaryのpack + ghostへのcopy/add
    ghost cotangentのpack + owner cotangentへのadd + ghost clear

src/UserDefinedFieldApplication.jl
    局所数式とoperations.exchange/reduceを組み合わせる
    SAIGA、MPI、Enzymeをimportしない

src/SAIGAOperationBinding.jl
    prepared planを型付きcallableへ接続する（配列・MiniFieldで共通）

test/custom_type_mpi_case.jl
    runtime/operation prepare、activity/ownership指定、有限差分検証
```

Adapterには数式、MPI call、Enzyme custom ruleを置かない。storage layoutと数式は
applicationが所有し、reverse communicationとSAIGA ruleはSAIGA側が所有する。

## package内部の分離

接続側が`SAIGA`と必要なbackendを読み込むと、Julia package extensionが有効になる。

```text
SAIGA Core
  ownership / role / adapter / operation specification

SAIGAMPIExt
  MPI runtime / prepared halo / prepared global sum / tag allocation

SAIGAEnzymeMPIExt
  primitive Enzyme rules / collective autodiff / cotangent assembly
```

## 実行

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
```

`test/runtests.jl`は、通常配列版、独自型版、halo mutation/resource版、callable activity版、
2次元スカラー版、行列成分版をMPI
1/2/4 rankで実行する。通常配列版はserial finite differenceと比較し、二段のAllreduceを
含む合成微分と、既存のreplicated shadowをrank数倍せず加算する回帰試験も含む。
halo版はoverwrite/accumulateの異なる随伴、同じplanを二回使うreverse、communicator
分離、tag上限、close順序、close後の利用拒否を検査する。
callable版はconstant field、constant reduction、`DuplicatedNoNeed`、直接の
`Enzyme.autodiff`、従来primitiveとの一致を検査する。直接Enzymeを呼ぶ場合の分散seedは
呼出側の責任であり、テストでは一rankだけにweight 1を置く。

application単独の実行は追加packageなしで確認できる。

```sh
julia --startup-file=no --project=@stdlib test/application_only.jl
```

2026-10-02の検証環境はJulia 1.12.6、Enzyme 0.13.199、MPI.jl 0.20.26。
既存ManifestのMPI.jl 0.20.27がローカルにないため、Manifestを変更せず一時環境で検証した。
別環境でlauncherを実行する場合は`SAIGA_TEST_PROJECT`にそのprojectの絶対pathを指定する。

runtimeは既定でcommunicatorを複製し、prepared haloは通信bufferを反復利用する。
終了時にはoperationを先にcloseする。

```julia
close(plans.halo)
close(plans.objective_sum)
close(runtime)
```

callableはplanを借りるだけで、新しいcommunicatorやbufferを確保しない。
primalとreverseが完了するまでplanを開いておき、所有する接続側がcloseする。

独自型版だけを2 rankで実行する場合:

```sh
mpiexec -n 2 julia --project=. test/custom_type_mpi_case.jl
```

## 2次元の例：一時配列を作り、その隣接点を使う

`cartesian_2d.jl`は、8×12の周期格子をMPIで分割する実行例である。
各点の入力を`x`、全rankで共有するスカラーを`alpha`として、次を計算する。

```text
w[i,j] = sin(alpha * x[i,j]) + x[i,j]^2 / 2
           ↓ wの上下左右の境界値を通信
y[i,j] = w[i,j] + (w[i-1,j] + w[i+1,j] + w[i,j-1] + w[i,j+1]) / 4
J      = 全格子点について y[i,j]^2 / 2 の和
```

`w`は事前確保したworkspaceへ上書きする。`y`の大きな配列は作らず、点ごとの
スカラーとして目的関数へ加える。求める勾配は入力`x`とパラメータ`alpha`についての
ものだが、途中の微分を伝えるために`w`にもshadowを用意する。

applicationの書き方は1次元版と同じである。

```julia
function objective!(operations, work::Field2D, input::Field2D, alpha)
    make_work!(work, input, alpha)
    operations.exchange(work)
    return operations.reduce(local_objective(work))
end
```

接続側で、2次元のプロセス配置と、実際に通信する型・局所サイズを指定する。

```julia
halo = SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D((2, 2)), work)
reduction = SAIGA.prepare(runtime, SAIGA.AllreduceSum())
operations = bind_operations(halo, reduction)
```

微分対象の指定は先の`SAIGA.autodiff`呼出しと同じでよい。`dinput`には各rankが所有する
領域の勾配が加算され、`gradients[4]`には全rankの寄与を合計した`alpha`の勾配が返る。
繰り返し微分する際、`dinput`を零にしなければ勾配は蓄積する。
`work`と`input`はこの例では別のstorageを持つ。

読む順序は以下のとおり。

1. `src/CartesianFieldApplication.jl`：独自型と局所数式。SAIGA・MPI・Enzymeには依存しない。
2. `src/CartesianFieldSAIGAAdapter.jl`：owned領域と成分のサイズ、各面のpack/copy/add、shadowの確保と初期化。
3. `cartesian_2d.jl`：通信の準備、微分対象の指定、計算後のclose。
4. `test/cartesian_2d_mpi_case.jl`：逐次計算・有限差分との比較と資源管理の検査。

SAIGA側では、1次元で使っていた「対向する二つの面の通信」を各軸へ適用する。
copyとaccumulateの違い、逆通信での加算・ghost shadowの消去、MPI requestの完了待ちは
既存の処理を共有する。**2次元用のEnzyme custom ruleや、局所数式の手書き微分は追加していない。**
格子固有の仕様は`src/CartesianHalo.jl`、経路作成は`ext/CartesianMPI.jl`に分離した。
これらはJulia packageから公開する格子用の機能であり、テンソルにも必須となる共通契約ではない。

この例の制限は、1格子点につき実数スカラー1個、CPUの`Float64`、周期境界、幅1の面通信、
reverse width 1である。これはスカラー例の範囲であり、後述の行列成分例では内部成分も通信する。
複素数の分散field対応と外部アプリケーションへの接続は別途検証が必要である。
角のghostは更新しないため、斜め隣接点を使う9点ステンシルには使えない。
rank番号は`cx + px * cy`（座標は0始まり）とし、MPIのrank並べ替えは行わない。
prepare後の局所サイズ変更は全rankで拒否し、新しいplanの作成を要求する。
各rankは同じ順序でprepare、通信、微分、closeを呼ぶ必要がある。
型・サイズ・隣接面長の不整合は検査するが、任意の局所例外やrank障害からの回復は未実装。
同じplanの並行使用、任意のstorage alias、複素数、GPUへの対応はこの検証に含めない。
prepareでは全rankの局所サイズを集め、各exchange/reverseでも検査用Allreduceを行う。
これは現在は`diagnostics`設定によらず実行される。大規模実行での通信回数削減や
request再利用は今後の課題であり、この小さな例からスケーラビリティは主張しない。

MPIの実装に合うlauncherを使い、例のディレクトリで実行する。

```sh
# 4 rank、2×2分割。引数はpxとpy。
julia --project=. -e 'using MPI; run(`$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=. cartesian_2d.jl 2 2`)'

# 2次元の検証だけを4 rankで実行。1×4、2×2、4×1を検査する。
julia --project=. -e 'using MPI; run(`$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=. test/cartesian_2d_mpi_case.jl`)'
```

2×2分割での実行結果は、丸めて次の値になる。

```text
objective = 87.22104269248594
d objective / d alpha = 118.09706396661849
norm(d objective / d input) = 37.48931951200244
```

テストは1/2/4 rankで、分割方向を変えた値・勾配、`Const`への切替、既存shadowへの加算、
同じplanの反復使用を調べる。overwriteとaccumulateは別々に随伴の内積一致を検査し、
局所サイズ1×1のように送信元の面が重なる場合も含める。
通信バッファはprepareで確保し、primalとreverseで同じ配列を再利用する。

`METRICS`行はrankごとに配列のpayload、通信バッファ量、ウォームアップ後の
primal/ADの割当て総量を表示する。`tape_reachable_bytes`はEnzymeのsplit tapeから
参照できるオブジェクトも含む量であり、tape専用の追加量やピークメモリーではない。
MPIのrequestなどには実行ごとの割当てが残る。「通信バッファを再利用する」ことは
「微分全体で追加メモリーを確保しない」ことを意味しない。

### 2026-10-19の検証結果

Julia 1.12.6、Enzyme 0.13.199、MPI.jl 0.20.26で実行した。
既存Manifestは変更せず、上記バージョンを解決した一時環境を使った。

| MPI rank数 | 検証したプロセス配置 | 2次元testsetの結果（各rank・各配置） |
|---|---|---|
| 1 | 1×1 | 85/85 |
| 2 | 1×2、2×1 | 87/87 |
| 4 | 1×4、2×2、4×1 | 87/87 |

2次元用testsetに加え、close後の使用拒否とtag不足も検査した。
既存4例を含むMPI launcherは15/15、package非依存のapplicationは5/5で通過した。
従来のoracleテストもhalo-stencil 17/17、adapter independence 96/96、
Cartesian descriptor 7/7、Region Program 18/18で通過した。
目的関数と勾配はSAIGAやghostを使わない逐次計算・中央有限差分と比較した。
勾配の比較許容誤差は`atol=rtol=2e-7`。

小さな8×12格子での計測値を、rankあたりのバイト数として示す。
ADはprimalとreverseを含む。数値はこの環境・この例に限る。

| 配置 | workspace配列 | input＋workspaceのshadow | 通信データ用バッファ | primalの割当て総量 | ADの割当て総量 |
|---|---:|---:|---:|---:|---:|
| 1×1 | 1120 | 2240 | 640 | 1568 | 10448 |
| 2×2 | 384 | 768 | 320 | 1568 | 9776 |

workspaceとshadowはghostを含むpayloadのみで、オブジェクト管理領域は含まない。
通信欄は8本の送受信配列の合計であり、MPI内部のメモリーやrequestは含まない。
split tapeの参照先を含む量は1×1で2688、2×2で1056 bytesだった。
この値を他の欄へ単純に足すと参照の重複を数える可能性がある。
ピークメモリー、実行時間の比較、スケーリングは未測定である。

## 行列成分の例：仕様の意味と随伴を別々に確認する

`src/MatrixFieldApplication.jl`は各格子点に2×3の実数行列を持つ独自型を定義する。
同じ型のlayoutパラメータにより、実際の配列を`storage[row,col,x,y]`にも
`storage[x,y,row,col]`にもできる。applicationにはSAIGA・MPI・Enzymeをimportしない。
数式は、別の行成分も使う非線形計算→workspace上書き→面通信→5点ステンシル→目的関数。
この例は行列成分の転送試験であり、QCD作用や行列積ライブラリの統合ではない。

Adapterは`src/MatrixFieldSAIGAAdapter.jl`に置く。従来のpack/copy/add/shadowに加え、
格子のサイズと各点の成分の形を別々に宣言する。

```julia
SAIGA.owned_shape(::MatrixAdapter, f::MatrixField) = f.shape
SAIGA.component_shape(::MatrixAdapter, f::MatrixField) = f.components # (2,3)
```

スカラー用Adapterでは`component_shape`を`()`とする。これは2D Cartesian profileの
追加要求であり、既存1D Adapterには要求しない。2D Adapterを新たに接続する際には
明示的に定義する必要がある。

通信バッファには、各面の点を順に並べ、その中では行番号、列番号の順で成分番号を
速く変化させる。1始まりの番号で、行`a`、列`b`、面上の点`t`の位置は
`a + nrow*((b-1) + ncol*(t-1))`である。この並びは物理的な配列配置によらない。
SAIGA側は成分数を含めてバッファ長を確認する。2×3と3×2は長さが同じでも違う形として拒否する。
shapeが同じでも成分の意味が違うケースまでは自動判定できず、Adapter側の契約となる。

`test/matrix_components_mpi_case.jl`は以下を分けて検査する。

- `C-PACK`：成分とrankを識別できる値を入れ、送信順と受信先を明示した期待値と比較する。
- `C-OVERWRITE` / `C-ACCUMULATE`：二回の通信の随伴と、ghost shadowの消去／保持を調べる。
- `C-COMPOSE`：Enzymeで普通の関数全体を微分し、独立した逐次計算の有限差分と比較する。
- `C-METADATA`：異なる成分shape、scalar/matrixの混在、実行時の成分変更を拒否する。
- `R-BUFFER`：同じ計画をprimal・reverse・再実行で使っても通信配列を再利用する。

rank間で二種類の配列配置を混在させ、通信試験では配置を入れ替えてもう一度実行する。
局所格子が1×1の場合も含む。2Dスカラー例と同じ通信primitiveとEnzyme ruleを使い、
行列専用のcustom ruleは追加していない。勾配比較は`atol=rtol=2e-7`、随伴の内積比較は
`atol=rtol=2e-11`で行う。

例のディレクトリで、次を実行する。

```sh
julia --project=. -e 'using MPI; run(`$(MPI.mpiexec()) -n 4 $(Base.julia_cmd()) --project=. test/matrix_components_mpi_case.jl`)'
```

仕様の入口は[spec/000](../../spec/000-overview.md)、通信の前提・保証・対応テストは
[spec/050](../../spec/050-communication-adjoint.md)、資源寿命は
[spec/060](../../spec/060-resource-lifecycle.md)にまとめた。通常関数経路と明示的Region Programは
別の要求として記述し、Leanや新しいIRは導入していない。
テスト結果は有限の入力・構成についての証拠であり、形式証明ではない。
CPU Float64・周期・幅1・面のみという範囲は維持し、複素数、任意alias、GPU、
tensor redistributionや外部アプリケーションへの接続の成功は主張しない。

### 2026-11-16の検証結果

Julia 1.12.6、Enzyme 0.13.199、MPI.jl 0.20.26、MPICH 5.0.1で実行した。
既存Manifestは変更せず、インストール済み依存関係を使った一時環境で検証した。
6例×1/2/4 rankのMPI launcherは18/18、application単独テストは9/9で成功。

| rank数 | 行列成分テストの配置 | 各rank・各配置の通過数 |
|---|---|---|
| 1 | 1×1 | 936/936 |
| 2 | 1×2、2×1 | 938/938 |
| 4 | 1×4、2×2、4×1 | 938/938 |

この数は各成分・各面のassertionを含み、対応機能の個数ではない。
通信の試験では各rankで両方のstorage layoutを使い、複数rankでは異なる配置を混在させた。
合成AD試験は1 rankでは成分優先、2/4 rankでは両配置をrank間で混在させて実行した。
独立した逐次目的関数の全入力成分とalphaの中央有限差分を比較し、既存shadowへの
勾配加算、workspace shadowの消費、成分shape不整合からの復帰も確認した。
既存2Dスカラー例は1 rankで85/85、2/4 rankの各配置で87/87。
従来のoracleも別プロセスで再実行し、halo-stencil 17/17、adapter independence 96/96、
Cartesian descriptor 7/7、Region Program 18/18で通過した。

行列例のピークメモリー・実行速度・スケーリングは今回評価していない。
先の2026-10-19のメモリー表はスカラー例の過去の測定値であり、行列例の値ではない。
