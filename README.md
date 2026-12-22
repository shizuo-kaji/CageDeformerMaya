# CageDeformerMaya

Cage-based mesh deformers (`cageDeformer` and `cageDeformerARAP`) for Autodesk Maya (2014–2027), implementing Lie-theoretic affine transformation blending and ARAP regularization.

<p align="center">
  <img src="docs/soldier-orig.png" alt="Soldier rest cage" height="240">
  <img src="docs/soldier-MLS-rigid-arap.png" alt="Soldier deformed" height="240">
  <img src="docs/cuboid-MLS-rigid-arap.png" alt="Cuboid MLS rigid ARAP" height="240">
</p>

## Installation & Usage / 導入と使い方

1. Download [**`CageDeformerMaya-all-platforms.zip`**](https://github.com/shizuo-kaji/CageDeformerMaya/releases/latest/download/CageDeformerMaya-all-platforms.zip) from [GitHub Releases](https://github.com/shizuo-kaji/CageDeformerMaya/releases/latest).
   - GitHub Actions CI builds binaries for **Windows (`.mll`, Maya 2018–2027)**, **macOS (`.bundle`, Maya 2019–2027; Universal `x86_64` + `arm64` for 2024+)**, and **Linux (`.so`, Maya 2018–2027)**.
   - Linux prebuilt `.so` binaries target EL8+ (glibc 2.28+, e.g., Rocky/RHEL 8/9, Ubuntu 20.04+); on older EL7 systems, build from source with `build.py`.
2. Extract the ZIP and drag and drop `install.mel` into the Maya viewport.
   - On Windows, extract to an ASCII-only folder path (spaces are supported, e.g. `C:/MayaPlugins/...`; Maya's module and Python plugin loaders on Windows do not load from paths containing non-ASCII characters).
   - Registers Maya versions (`2014`–`2027`) in a single `.mod` file, clears macOS Gatekeeper quarantine (`com.apple.quarantine`), adds a **Cage** button to the `KajiDeformers` shelf, and opens the bilingual (EN / 日本語) UI.
3. Select a cage mesh first, Shift-select the target mesh, and click **Create cageDeformer** (or **Create cageDeformerARAP**).
   - Sample scenes (`examples/*.ma`) can be opened from the **Samples** menu in the UI.
- **Note (Rest Pose)**: The cage bind pose is computed in memory when the scene first evaluates. Save scenes and start batch renders from the cage rest pose (use **Rebind** if you intentionally edit the rest cage).
- **Updating**: Extract the new Release ZIP (into a separate folder on Windows to avoid locked `.mll` files) and drag and drop the new `install.mel` into Maya. This updates the `.mod` path, shelf button, and UI (if the old plugin is in use in the current scene, restart Maya once). Alternatively, close Maya and overwrite the existing folder.

### 日本語
1. [GitHub Releases](https://github.com/shizuo-kaji/CageDeformerMaya/releases/latest) から [**`CageDeformerMaya-all-platforms.zip`**](https://github.com/shizuo-kaji/CageDeformerMaya/releases/latest/download/CageDeformerMaya-all-platforms.zip) をダウンロードします（GitHub Actions CI が Windows `.mll` / macOS `.bundle` [2024+ Universal] / Linux `.so` をビルドして同梱）。
   - Linux 版バイナリ（`.so`）は EL8 以降（glibc 2.28+）を対象としています（EL7 環境では `build.py` でソースビルドしてください）。
2. ZIP を展開し、`install.mel` を Maya のビューポートにドラッグ＆ドロップするとモジュールが登録されます（`Maya.env` の編集は不要で、macOS の検疫属性 `com.apple.quarantine` も解除されます）。
   - Windows では非 ASCII 文字（日本語フォルダ名など）を含まないパスへ展開してください（スペースは可。例: `C:/MayaPlugins/...`）。
3. 複数バージョンの Maya が 1 つの `.mod` ファイルに登録され、`KajiDeformers` シェルフのボタンから日英切替対応 UI（PyMEL 不要）を開けます。
   - サンプルシーン（`examples/*.ma`）は UI の **サンプル** メニューから開けます。
- **注意（レストポーズ）**: ケージのバインド姿勢はシーンの初回評価時にメモリ上で計算されます。シーンの保存やバッチレンダリングの開始フレームはケージのレストポーズに合わせてください（レストケージ変更時は **再バインド** を実行）。
- **アップデート方法**: 新しい Release ZIP を展開し（Windows で Maya 起動中は `.mll` ロック回避のため別フォルダへの展開を推奨）、新しい `install.mel` をドラッグ＆ドロップすると `.mod` の参照先・シェルフ・UI が更新されます（現在のシーンで旧ノードを使用中の場合のみ Maya を再起動してください。Maya 終了中なら既存フォルダの上書き展開でも更新できます）。

## Directory Structure

```text
├── include/           # Shared C++ headers (AffineLib, MeshMaya, tetrise, laplacian, distance, ...)
├── src/               # Plugin sources (cageDeformer, cageDeformerARAP)
├── scripts/           # PyMEL-free bilingual UI (ui_cageDeformer.py)
├── plug-ins/<version>/ # Populated by GitHub Releases ZIP (or local build.py); repo stays binary-free
├── icons/             # Shelf icon (cageDeformer.svg)
├── examples/          # Sample scenes (.ma, Maya 2018–2027)
├── docs/              # Example images
├── CMakeLists.txt     # Cross-platform CMake build (Maya 2016–2027)
├── build.py           # Out-of-tree builder
└── install.mel        # Drag-and-drop Maya module installer
```

## Building from Source / ソースからのビルド

```bash
python -X utf8 build.py --maya 2027
```

## Legacy Usage / 従来の起動方法

Existing scenes and scripts remain compatible (`cageDeformer` `0x00000200`, `cageDeformerARAP` `0x00000202`):

```python
import ui_cageDeformer as ui
ui.UI_CageDeformer()
```

## References

- S. Kaji and H. Ochiai, *A Concise Parametrization of Affine Transformation*, SIAM Journal on Imaging Sciences, Vol. 9, Issue 3, pp. 1355–1373, 2016. doi:[10.1137/16M1056936](https://doi.org/10.1137/16M1056936)
- S. Kaji, *Tetrisation of Triangular Meshes and Its Application in Shape Blending*, Mathematical Progress in Expressive Image Synthesis III, Springer, pp. 7–19, 2016. doi:[10.1007/978-981-10-1076-7_2](https://doi.org/10.1007/978-981-10-1076-7_2)
- T. Ju, S. Schaefer, and J. Warren, *Mean value coordinates for closed triangular meshes*, ACM SIGGRAPH 2005.
- AffineLib: https://github.com/shizuo-kaji/AffineLib

## License

MIT License.
