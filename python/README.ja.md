# sde_wa — Python バインディング (プロトタイプ)

[English](README.md)

SDE_WA の C ライブラリを Python から使うための薄いラッパーです.
[cffi](https://cffi.readthedocs.io/) で C のコア (`src/`) をそのまま拡張モジュールとしてビルドし,
その上に NumPy ベースのインターフェースを載せています. 計算自体はすべて C ライブラリが行います.

対象とする SDE は

$$
dY_t = V_0(Y_t)\,dt + \sum_{i=1}^{d} V_i(Y_t)\,dB^i_t \quad(\text{伊藤形}),\qquad
dY_t = V_0(Y_t)\,dt + \sum_{i=1}^{d} V_i(Y_t)\circ dB^i_t \quad(\text{Stratonovich 形})
$$

($Y_t\in\mathbb{R}^N$, $B$ は $d$ 次元 Brown 運動) で, 次のスキームが使えます.

| 名前 | スキーム | 弱収束次数 |
|---|---|---|
| `"EM"` | Euler–Maruyama | 1 |
| `"NV"` | Ninomiya–Victoir | 2 |
| `"NN"` | Ninomiya–Ninomiya | 2 |

> **状態**: プロトタイプ (バージョン 0.1.0). API は今後変わる可能性があります.

## インストール

C コンパイラ, Python 3.10 以上, NumPy, cffi, setuptools (`compile_c` が実行時に使う) が必要です. リポジトリのルートで

```sh
pip install .            # テストも走らせるなら pip install ".[test]"
```

開発中にその場でビルドする場合は

```sh
python python/sde_wa_build.py     # python/sde_wa/ に拡張モジュールを生成
PYTHONPATH=python python -c "import sde_wa"
```

テスト:

```sh
pip install ".[test]" && pytest python/tests
```

## 最小例

Ornstein–Uhlenbeck 型の伊藤 SDE $dX = -X\,dt + 0.3X\,dB$ で $E[X_1^2]$ を NN スキームで計算します.

```python
import sde_wa

sde = sde_wa.SDE(
    1,                                     # N = dim Y
    [lambda y: -y,                         # V_0
     lambda y: 0.3 * y],                   # V_1
    sde_type="ito",
    jacobians=[None, lambda y: [[0.3]]],   # V_1 の Jacobi 行列 (後述)
)
nn = sde_wa.Solver(sde, "NN")
mean, se = nn.expectation(lambda Y: Y[:, 0]**2, y0=[1.0], T=1.0,
                          n_steps=8, n_paths=100_000, rng=0)
print(mean, "+-", 2 * se)                  # 真値 exp(-2 + 0.09) = 0.1481...
```

## SDE の指定: `sde_wa.SDE`

```python
sde_wa.SDE(dim_y, V, sde_type="ito", jacobians=None, exp_flows=None, params=None)
```

| 引数 | 意味 |
|---|---|
| `dim_y` | $N$ ($Y$ の次元) |
| `V` | 長さ $d+1$ の列 $V_0,\dots,V_d$. $d$ = `len(V) - 1` が Brown 運動の次元になる |
| `sde_type` | `"ito"` または `"stratonovich"` |
| `jacobians` | 長さ $d+1$. 第 $i$ 成分は $V_i$ の Jacobi 行列 $J[j,k]=\partial V_i^j/\partial y^k$ ($N\times N$). 第 0 成分は使われない (`None`) |
| `exp_flows` | 長さ $d+1$, 省略可. 第 $i$ 成分は $V_i$ の厳密な流れ $\exp(sV_i)(y)$. NV のみが使い, 与えた成分は Runge–Kutta の代わりに使われる. 第 0 成分は **Stratonovich ドリフト** の流れ |
| `params` | コンパイル済み関数に `void *params` として渡される値 (後述) |

**Jacobi 行列が必要な場合.** 伊藤形と Stratonovich 形のドリフトの変換

$$
V_0^{\mathrm{Str}} = V_0^{\mathrm{Ito}} - \frac12\sum_{i=1}^d (DV_i)\,V_i
$$

に $DV_1,\dots,DV_d$ が必要です. NV と NN は Stratonovich 形で, EM は伊藤形で定式化されているので,

* 伊藤形の SDE を NV/NN で解く場合,
* Stratonovich 形の SDE を EM で解く場合

に `jacobians` が必要です. 足りない場合は実行時に `SDEWAError` (`SDE_WA_EINVAL`) になります.

## ベクトル場の渡し方

`V`, `jacobians`, `exp_flows` の各成分には, 次のいずれも渡せます. 混在も可能です.

### 1. Python の callable (最も簡単, 最も遅い)

| 種類 | シグネチャ |
|---|---|
| ベクトル場 | `V(y) -> 長さ N の配列` |
| Jacobi 行列 | `J(y) -> N×N の配列` |
| 厳密な流れ | `E(s, y) -> 長さ N の配列` |

`y` は形 `(N,)` の NumPy 配列です. この配列は呼び出しごとに再利用されるので,
書き換えたり保存したりしないでください (保存するなら `y.copy()`).
パラメータは closure で渡してください (`params` は Python 関数には渡りません).
例外を送出すると, そのステップは中断され, `SDEWAError` (`SDE_WA_EVF`) の `__cause__` として元の例外が再送出されます.

1 回の評価ごとに C から Python を呼ぶので, 1 評価あたり数 µs かかります.
NV/NN は 1 ステップで Runge–Kutta のために多数回ベクトル場を評価するので,
試作・検証用と考えてください.

### 2. C ソースを実行時にコンパイル: `sde_wa.compile_c` (最速)

```python
cf = sde_wa.compile_c("""
int V0(const double y[], double dy[], void *p){
  const double *q = p;  dy[0] = q[0] + q[1]*y[0];  return 0; }
int V1(const double y[], double dy[], void *p){
  const double *q = p;  dy[0] = q[3] + q[2]*y[0];  return 0; }
int J1(const double y[], double *J[], void *p){
  const double *q = p;  (void)y;  J[0][0] = q[2];  return 0; }
""", vf=["V0", "V1"], jacobian=["J1"])

sde = sde_wa.SDE(1, [cf["V0"], cf["V1"]], "ito",
                 jacobians=[None, cf["J1"]], params=[0.5, -1.0, 0.4, 0.3])
```

関数は C ライブラリと同じシグネチャ

```c
int V(const double y[], double dy[], void *params);              /* ベクトル場 */
int J(const double y[], double *dVdy[], void *params);           /* Jacobi 行列 */
int E(double s, const double y[], double exp_sVy[], void *params); /* 厳密な流れ */
```

を持ち, 成功時に 0 を返します (0 以外は `SDE_WA_EVF`). `<math.h>` は自動で include されます.
コンパイル結果はソースのハッシュで `~/.cache/sde_wa` (環境変数 `SDE_WA_CACHE_DIR` で変更可) にキャッシュされ,
2 回目以降はコンパイラを呼びません.

`params` に NumPy 配列 (またはリスト) を渡すと, float64 の連続配列に変換されてその先頭アドレスが
`void *params` として渡されます. cffi のポインタや整数アドレスも渡せます.

すべての関数がコンパイル済みのときは Python を経由せず, C ライブラリが直接その関数を呼びます
(`sde.is_compiled` が `True`).

### 3. numba の `cfunc` (Python の文法でコンパイル済みの速度)

numba がインストールされていれば, `numba.cfunc` で作った関数をそのまま渡せます
(`.address` 属性を持つオブジェクトとして扱われます). 一般に, 任意の C 関数ポインタ
(cffi のポインタ, 整数アドレス) を渡せます.

```python
from numba import cfunc, types
sig = types.intc(types.CPointer(types.double), types.CPointer(types.double),
                 types.voidptr)

@cfunc(sig)
def V0(y, dy, p):
    dy[0] = -y[0]
    return 0
```

Jacobi 行列は `types.CPointer(types.CPointer(types.double))` で `J[j][k]` に書き込みます.

### 速度の目安

`python/examples/callbacks.py` (2 次元, $d=1$, 8 ステップ) での 1 パスあたりの時間 (この環境での一例):

| | EM | NV | NN |
|---|---|---|---|
| Python callable | 98 µs | 160 µs | 326 µs |
| `compile_c` | 0.36 µs | 0.89 µs | 1.42 µs |
| `numba.cfunc` | 0.41 µs | 1.15 µs | 1.98 µs |

## 解く: `sde_wa.Solver`

```python
solver = sde_wa.Solver(sde, alg="NN", rk_order=5, fp_check="step")
```

* `alg`: `"EM"`, `"NV"`, `"NN"`.
* `rk_order`: NV/NN の常微分方程式の流れを計算する Runge–Kutta 法の次数 (5 または 7). EM では無視.
* `fp_check`: NaN/無限大の検査. `"none"`, `"step"` (各ステップの入出力, 既定), `"all"` (ユーザー関数の各評価も).
* `Solver` はスレッドセーフではありません. スレッドごとに作ってください.

### 乱数入力の形式

1 ステップあたりの乱数入力は長さ $k$ のベクトル (`solver.rv_per_step`) です.

| スキーム | $k$ | 内容 |
|---|---|---|
| EM | $d$ | i.i.d. $N(0,1)$ |
| NV | $1+d$ | 第 0 成分が公平なコイン ($0$ または $1$; $1$ で $V_1,\dots,V_d$ の順, $0$ で逆順), 続いて i.i.d. $N(0,1)$ が $d$ 個 |
| NN | $2d$ | i.i.d. $N(0,1)$: $(\eta^1_1,\dots,\eta^d_1,\eta^1_2,\dots,\eta^d_2)$ |

### メソッド

* `solver.simulate(y0, T, n_steps, n_paths=None, rng=None, rv=None, return_paths=False)`
  — $[0,T]$ を `n_steps` 等分して `n_paths` 本のパスを計算します. パスとステップのループは C で回ります.
  * `y0`: 形 `(N,)` または `(n_paths, N)`.
  * `rv`: 形 `(n_paths, n_steps, k)` の乱数入力. 省略すると `rng` から生成します.
  * 戻り値: 形 `(n_paths, N)` の $Y_T$, `return_paths=True` なら形 `(n_paths, n_steps+1, N)` のパス全体.
* `solver.random_inputs(n_paths, n_steps, rng=None)` — 擬似乱数による `rv` を作ります.
* `solver.expectation(f, y0, T, n_steps, n_paths, rng=None, batch_size=100_000)`
  — $E[f(Y_T)]$ の Monte Carlo 推定値と標準誤差 `(mean, se)` を返します. `f` は形 `(m, N)` の配列を受け取り, 形 `(m,)` (または `(m, p)`) を返す関数. メモリを抑えるため `batch_size` 本ずつ計算します.
* `solver.step(h, y, rv)` — 幅 `h` の 1 ステップ. `rv` は長さ $k$.
* `solver.enumerate_inputs(n_steps)` — 各 $N(0,1)$ を 3 点 Gauss–Hermite 則 ($\pm\sqrt3$ に重み $1/6$, $0$ に $2/3$; 5 次までのモーメントが一致) で置き換え, NV のコインも列挙した離散モデルの全入力 `rv` と重み `w` を返します. スキームの弱収束次数は変わらず, `w @ f(simulate(..., rv=rv))` は **スキームの期待値そのもの** になるので, Monte Carlo 誤差なしに弱誤差を調べられます. パス数は $c^{n}$ ($c = 3^d, 2\cdot3^d, 9^d$) なので小さい $d$, $n$ 向けです.

### 準モンテカルロ

`rv` を自分で作れば準モンテカルロ法も使えます. 例えば SciPy の Sobol 列では

```python
from scipy.stats import qmc, norm

k = solver.rv_per_step
u = qmc.Sobol(d=n_steps * k, scramble=True, seed=0).random(2**16)
u = u.reshape(-1, n_steps, k)
rv = norm.ppf(u)
if solver.alg == "NV":
    rv[:, :, 0] = u[:, :, 0] >= 0.5        # コイン
Y = solver.simulate(y0, T, n_steps, rv=rv)
```

## エラー処理

C ライブラリがエラーを返すと `sde_wa.SDEWAError` が送出されます. 属性 `code` は C の戻り値
(`1`: `SDE_WA_NOMEM`, `2`: `SDE_WA_EINVAL`, `3`: `SDE_WA_EVF`, `4`: `SDE_WA_ENONFINITE`),
`path`, `step` は `simulate` で失敗したパスとステップの番号です. Python 関数が例外を送出した場合は,
それが `__cause__` になります.

ベクトル場は, $y$ が定義域の外にあるとき (例えば分散が負) に NaN を返したり値を切り詰めたりせず,
0 以外を返す (Python なら例外を送出する) ことが推奨されます. 弱近似スキームは $Y$ を SDE の定義域内に保つとは限らないためです.

## 例題

* [`examples/weak_order.py`](examples/weak_order.py) — 非可換なベクトル場を持つアフィン SDE
  $dX=(a+bX)\,dt+(e+cX)\,dB$ (モーメントが閉じた線形 ODE を満たすので $E[X_T^k]$ が正確に分かる) で,
  (1) `enumerate_inputs` による Monte Carlo 誤差のない弱誤差と次数, (2) 通常の Monte Carlo を比較します.
* [`examples/callbacks.py`](examples/callbacks.py) — 2 次元 Stratonovich SDE (C の `examples/quickstart.c` と同じ) を
  Python callable, `compile_c`, numba の 3 通りで解き, 結果の一致と速度を比較します. $V_1$ の厳密な流れ (回転) も与えています.

`weak_order.py` の出力 (第 1 部, $T=0.25$, $f(x)=x^4$):

```
  scheme   n    paths   weak error  order
  EM       2        9    2.334e-02
  EM       4       81    1.178e-02   0.99
  EM       8     6561    5.909e-03   0.99
  NV       1        6    9.146e-03
  NV       2       36    2.511e-03   1.87
  NV       4     1296    6.577e-04   1.93
  NN       1        9    7.278e-03
  NN       2       81    2.106e-03   1.79
  NN       4     6561    5.656e-04   1.90
```

## 制限事項 (プロトタイプ)

* Python callable を 1 つでも使う場合, $d \le 64$.
* パス方向のベクトル化 (NumPy 配列で全パスを一度に評価) はしていません. C のコアは 1 パスずつ計算するためです. 速度が必要な場合はコンパイル済みの関数を使ってください.
* 時間に依存するベクトル場は C ライブラリと同様に未対応です (状態に時間を加えて扱えます).
* Linux でのみ試験しています. macOS は C コンパイラがあれば動くはずです. Windows は未検証です.

## ライセンス

C ライブラリと同じ LGPL-2.1-only です.
