# ヤリイカの巨大軸索172,800本だけでBad Apple!!を再現してみた

[![完成動画](https://i.ytimg.com/vi/tLI3tzxWL98/hqdefault.jpg)](https://www.youtube.com/watch?v=tLI3tzxWL98)

映像も音声も、ホジキン・ハクスリー（HH）模型のヤリイカ巨大軸索を通して再現した記録。
完成動画は約3分、全編で約6億回近い活動電位が発生した。

- 完成動画：https://www.youtube.com/watch?v=tLI3tzxWL98
- 検証結果：[validation/RESULTS.md](validation/RESULTS.md)

## 概要

| 項目 | 内容 |
|---|---|
| 映像 | 480×360、1ピクセル＝1本のHH軸索（合計172,800本） |
| 音声 | 8,192本のHH軸索集団、モノラル20kHz |
| 模型 | 古典的ホジキン・ハクスリー模型（1952） |
| 時間刻み | dt = 0.05ms（映像は1フレーム＝10ms＝200ステップ） |
| 冒頭20秒の発火数 | 映像55,165,893回、音声18,885回 |
| 音声の再現度 | 元音源との相関0.983、SNR 14.49dB（最適ゲイン時） |

実物のイカの神経ではなく、HH模型による数値シミュレーションである。

## ファイル構成

| ファイル | 内容 |
|---|---|
| `hh_bad_apple_grouped.c` | 映像・厳密版（同一入力履歴の代表計算のみ） |
| `hh_bad_apple_fast.c` | 映像・高速版（定常状態スキップ＋位相補正） |
| `hh_audio.c` | 音声版（8,192本の軸索集団） |
| `validation/` | dt比較・音声スペクトル・長時間定常誤差の検証コードと結果 |

## 映像の仕組み

以下は冒頭20秒での条件と結果。全編も同じ方式で回している。

- 解像度：**480×360**（使用した素材コピーのネイティブ解像度。縮小もアップスケールもなし）
- **1ピクセル＝1本のHH軸索**、合計172,800本
- 600フレーム、30fps、20秒
- 元映像を二値化し、白ピクセルの軸索にだけ注入電流 30 µA/cm² を流す。黒ピクセルは無注入
- 1フレーム＝シミュレーション時間10ms（dt 0.05ms × 200ステップ）
- 明るさ＝そのフレーム区間内の膜電位の最大値。−70〜+40mVを0〜255に写像
- 白が続く領域は反復発火に落ち着き、スパイクのピークが約+21mVまで下がる（Naチャネル不活化）ため薄グレー（約211）になる
- 黒→白に変わったばかりの輪郭は静止状態から発火して約+43mVまで上がるため、一瞬真っ白に光る
- 20秒間の総発火数：55,165,893回

### 厳密な最適化（近似ではない）

模型は決定論的で軸索同士は独立なので、入力履歴が同一のピクセルは状態も同一になる。
そこで履歴ごとに代表1本だけ計算し、同じ履歴のピクセル全てにその状態を使う
（600フレーム時点で最大93,367種類の履歴）。
30フレームのテストで、全ピクセル個別計算と出力がバイト単位で一致することを確認済み。

## 音声の仕組み

- **8,192本のHH軸索集団**に音声を通した
- 元音声をモノラル20kHzに変換（1サンプル＝dt 0.05msに一致）。ピークを0.9に正規化
- 音声波形 $x(t)$ を、全軸索共通の注入電流として符号化する：

$$
I(t) = I_0 + K_p x(t) + K_d (x(t) - x(t-1))
= -4 + 2.5x(t) + 150(x(t) - x(t-1))\ \mathrm{\mu A/cm^2}
$$

- $K_p$ 項：比例項（膜コンダクタンス分）
- $K_d$ 項：微分プリエンファシス。膜容量による低域通過特性を近似的に補償する固定係数。
軸索のイオン電流を打ち消す計算はしていないので、膜自身のフィルタリング・
非線形性・スパイクは出力に残る
- 各軸索のコンダクタンスは±15%、注入電流オフセットは±1 µA/cm²のばらつきを持たせ、
全軸索が完全同期発火しないようにした
- 出力＝集団平均膜電位（mV、20kHz）。平均除去とゲイン調整（RMS 0.18、
ピーク±0.95でクリップ、クリップ率0.011%）だけして音声に戻した
- 結果：平均膜電位−69.96mV、範囲−76.64〜−53.80mV（ほぼ閾値下、ときどき発火）、
総発火数18,885回（1本あたり2.3回/20秒）
- 元音声との比較：相関0.983、SNR 14.49dB（最適ゲイン時）

### なぜ閾値下なのか

HH軸索の反復発火は最大でも約100Hz程度で、音声波形を発火率で直接表すことはできない。
そこで膜電位そのものをアナログ信号として使う方式にした。駆動を強くすると
スパイクが増えて音は荒れる（例：$I_0=0, K_p=5, K_d=120$ ではSNR約1.7dB）。
採用したパラメータは、聴き取れる明瞭さと、ときどきスパイクが混じる
「ヤリイカっぽさ」の中間を狙ったもの。

## 模型（映像・音声共通）

古典的ホジキン・ハクスリー（1952）パラメータ、現代の絶対電位表記：

- $C_m = 1\ \mathrm{\mu F/cm^2}$
- $g_{Na} = 120,\ g_K = 36,\ g_L = 0.3\ \mathrm{mS/cm^2}$
- $E_{Na} = +50,\ E_K = -77,\ E_L = -54.387\ \mathrm{mV}$
- 初期値 $V = -65\ \mathrm{mV}$、ゲーティング変数は定常値
- ゲーティング変数：Rush–Larsen更新（速度定数は0.05mV刻みで表引き）
- 膜電位：前進オイラー法、dt = 0.05ms

$$
C_m \frac{dV}{dt} = I_{inj} - g_{Na} m^3 h (V - E_{Na})
- g_K n^4 (V - E_K) - g_L (V - E_L)
$$

$$
\frac{dm}{dt} = \alpha_m(V)(1-m) - \beta_m(V)m \quad (h, n \text{も同様})
$$

$$
\begin{aligned}
\alpha_m &= 0.1(V+40)/(1-e^{-(V+40)/10}), & \beta_m &= 4e^{-(V+65)/18} \\
\alpha_h &= 0.07e^{-(V+65)/20}, & \beta_h &= 1/(1+e^{-(V+35)/10}) \\
\alpha_n &= 0.01(V+55)/(1-e^{-(V+55)/10}), & \beta_n &= 0.125e^{-(V+65)/80}
\end{aligned}
$$

## 再現手順

元映像・元音声（`source.mp4`）はこのリポジトリに含まれないので、各自用意すること。
フレーム数・解像度は素材に合わせてコマンドの引数を調整すること。

### 依存関係のインストール

Linux (Debian/Ubuntu):

```sh
sudo apt update
sudo apt install -y build-essential ffmpeg python3 python3-numpy
```

Windows (PowerShell):

```powershell
winget install -e --id MSYS2.MSYS2
winget install -e --id Gyan.FFmpeg
winget install -e --id Python.Python.3.12
py -m pip install numpy
```

```sh
# MSYS2 UCRT64で実行
pacman -Syu
pacman -S --needed mingw-w64-ucrt-x86_64-gcc
```

### 冒頭20秒

```sh
# 映像
gcc -O3 -march=native -ffast-math -fopenmp -o hh_bad_apple_grouped hh_bad_apple_grouped.c -lm
ffmpeg -i source.mp4 -frames:v 600 -vf format=gray -f rawvideo start600.raw
./hh_bad_apple_grouped 480 360 600 200 0.05 30 start600.raw > hh600.raw
ffmpeg -f rawvideo -pix_fmt gray -s 480x360 -r 30 -i hh600.raw \
-c:v libx264 -pix_fmt yuv420p -crf 16 bad_apple_hodgkin_huxley_480x360.mp4

# 音声
gcc -O3 -march=native -ffast-math -fopenmp -o hh_audio hh_audio.c -lm
ffmpeg -i source.mp4 -t 20 -vn -ac 1 -ar 20000 -f f32le audio20_20k.f32
./hh_audio 8192 -4 2.5 150 audio20_20k.f32 hh_audio_meanV.f32

# 集団平均膜電位を音声に戻す（平均除去＋ゲイン調整のみ）
python3 - <<'PY'
import numpy as np
v = np.fromfile('hh_audio_meanV.f32', dtype=np.float32).astype(np.float64)
v -= v.mean()
v *= 0.18 / np.sqrt(np.mean(v ** 2))
np.clip(v, -0.95, 0.95).astype(np.float32).tofile('hh_audio_decoded.f32')
PY

# 映像と合成
ffmpeg -i bad_apple_hodgkin_huxley_480x360.mp4 \
-f f32le -ar 20000 -ac 1 -i hh_audio_decoded.f32 \
-c:v copy -c:a aac -shortest bad_apple_hodgkin_huxley_with_squid_audio.mp4
```

## 全編を回す場合（高速版）

`hh_bad_apple_fast.c` は、履歴グループ化に加えて「定常状態スキップ」を入れた版。
フレーム開始時と終了時で状態がほぼ一致したグループ（白の反復発火が周期に乗った、
または黒で静止状態に減衰した）は、入力が変わらない間シミュレーションを省略し、
前フレームの膜電位最大値を再利用する。許容誤差は V < 0.05mV、
ゲーティング変数 < 0.001（明るさ1階調＝0.43mVより十分小さい）。
反復発火の周期（約10.02ms）とフレーム長（10ms）のずれによる位相の
陳腐化を防ぐため、入力が変わる時点で凍結状態を
「スキップ時間 mod 周期」だけ進める位相補正も入れている。

冒頭600フレームでの検証（厳密版と比較、実質1.5コア程度の環境）：

- 厳密版：88.7秒
- 高速版：28.8秒（約3.1倍）
- 出力一致率：99.875%のピクセルが完全一致、平均差0.00125階調、最大差1階調
（位相補正前は平均差0.041階調、最大差26階調だった）

全編（6,569フレーム）の見積もり：映像のフレーム間変化量は全編平均が
冒頭600フレームの約1.17倍なので、高速版で約5〜7分。
音声（8,192本、全編約219秒）は約6分。合計約12分程度
（実質1.5コア程度の環境での見積もり）。

作者環境（AMD Ryzen 7 5800X3D 8-Core Processor）では、
CPU版コードで映像・音声合わせて約2分程度と推定される。

なお現行コードはCPU用でGPUは使っていない。仮にCUDA版にした場合の計算量は、
映像が約2,270億ニューロンステップ、音声が約359億ニューロンステップ、
合計約2,629億ニューロンステップ。RTX 4070（12GB）なら
5〜20秒程度で終わる計算になる（見積もり）。

```sh
# 映像・全編
gcc -O3 -march=native -ffast-math -fopenmp -o hh_bad_apple_fast hh_bad_apple_fast.c -lm
ffmpeg -i source.mp4 -vf format=gray -f rawvideo full.raw
./hh_bad_apple_fast 480 360 6569 200 0.05 30 full.raw > full_hh.raw
ffmpeg -f rawvideo -pix_fmt gray -s 480x360 -r 30 -i full_hh.raw \
-c:v libx264 -pix_fmt yuv420p -crf 16 full_hh.mp4

# 音声・全編
ffmpeg -i source.mp4 -vn -ac 1 -ar 20000 -f f32le audio_full_20k.f32
./hh_audio 8192 -4 2.5 150 audio_full_20k.f32 hh_audio_full_meanV.f32
# デコードと合成は冒頭20秒の手順と同じ
```

## 検証

dt比較・数値誤差、音声の周波数特性・スペクトル比較、
高速版の長時間定常誤差を [validation/RESULTS.md](validation/RESULTS.md) にまとめた。
要点：

- dt=0.05msでは発火周期が約1%短く、定常ピークが約+1.35mV過大。
映像の輝度では平均+0.93階調の明るさのずれになる。
dt=0.025msで平均差0.045階調まで下がり、計算時間は約2倍。
- 音声は小信号では全帯域±0.08dB以内で平坦。歪みは
「低周波×大振幅」で集団が発火し始めることが原因で、
200Hz以上または振幅0.27以下ではほぼ線形。
- 高速版は長時間スキップ後の遷移で最大125階調の誤差が出ていたが、
位相補正により最大4階調（実映像の冒頭600フレームでは最大1階調）になった。

検証コードの実行例：

```sh
gcc -O3 -march=native -ffast-math -o hh_dt_validation validation/hh_dt_validation.c -lm
./hh_dt_validation
python3 validation/analyze_audio_spectrum.py audio20_20k.f32 hh_audio_meanV.f32 20000 spectrum.svg
python3 validation/audio_tone_sweep.py./hh_audio 2048
python3 validation/long_settled_test.py./hh_bad_apple_grouped./hh_bad_apple_fast
```

## 正直な注記

- 音声はモノラル20kHz。符号化に微分プリエンファシスを使っている
- 映像の計算は「同一履歴の代表計算」という厳密な最適化を使っている（近似ではない）。
高速版の定常状態スキップは近似だが、誤差は検証済み（最大1階調、冒頭600フレーム）
- 素材コピーの解像度が480×360だったため、それをそのまま使った（アップスケールはしていない）
- dt=0.05msの数値誤差として、輝度に平均+0.93階調程度の系統的なずれがある

## クレジット・参考文献

- Music: Bad Apple!! feat. nomico
- Original: ZUN / Lyrics: Haruka / Vocal: nomico /
Arrangement: Masayoshi Minoshima / Shadow PV: あにら
- Hodgkin, A. L. & Huxley, A. F. (1952).
A quantitative description of membrane current and its application to
conduction and excitation in nerve. *J. Physiol.* 117, 500–544.
DOI: [10.1113/jphysiol.1952.sp004764](https://doi.org/10.1113/jphysiol.1952.sp004764)

Fan-made scientific simulation. Not affiliated with the original creators.
