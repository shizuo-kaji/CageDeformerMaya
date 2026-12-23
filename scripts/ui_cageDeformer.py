# -*- coding: utf-8 -*-
from __future__ import print_function, division, unicode_literals

"""
PyMEL-free bilingual (EN / JP) UI for CageDeformer plugins (Maya 2014 - 2027).

Legacy usage:
    import ui_cageDeformer as ui
    ui.UI_CageDeformer()
"""

import os
import maya.cmds as cmds
import maya.mel as mel

DEFORMER_TYPES = ["cageDeformer", "cageDeformerARAP"]
OPT_LANG = "kaji_maya_ui_lang"

_TEXT = {
    "en": {
        "title": "Cage Deformer",
        "how_title": "How to Use",
        "how_body": (
            "1. Select the cage mesh first, then Shift-select the target mesh.\n"
            "2. Click a Create button below.\n"
            "3. Click 'Edit Cage Vertices (F9)' (or press F9 / right-click cage -> Vertex)\n"
            "   and move/rotate/scale individual cage vertices to deform.\n"
            "   (Moving the cage in Object Mode [F8] only moves it rigidly.)"
        ),
        "create_basic": "Create cageDeformer",
        "create_arap": "Create cageDeformerARAP",
        "create_mvc": "Create cageDeformerMVC",
        "paint": "Paint Weights",
        "gen_cage": "Generate Bounding Cage",
        "open_sample_btn": "Open Sample Scene",
        "refresh": "Refresh",
        "lang_btn": "日本語",
        "edit_cage": "Edit Cage Vertices (F9)",
        "cage_disp": "Cage Display",
        "sel_target": "Target",
        "select": "Select",
        "rebind": "Rebind",
        "reset_cage": "Reset Cage",
        "set_cage": "Set Cage",
        "paint_card": "Paint",
        "delete": "Delete",
        "sec_basic": "Basic",
        "sec_weights": "Weights",
        "sec_arap": "ARAP Regularization",
        "presets": "Presets:",
        "p_lie": "Lie (SRL)",
        "p_se": "Screw (SSE)",
        "p_mvc": "MVC",
        "p_rigid": "Rigid Smooth",
        "p_linear": "Fast Linear",
        "p_cotan": "Cotan Harmonic",
        "empty": "No cage deformer nodes in the current scene.",
        "sel_none": "Selection: none (select cage -> target, or select 1 target mesh for Generate Cage)",
        "sel_one": "Selection: Target = {0} (click 'Generate Bounding Cage' or select cage first)",
        "sel_ready": "Ready: Cage = {0}  ->  Target = {1}",
        "card_conn": "Cage: {0}  ->  Target: {1}",
        "warn_sel_create": "Select a cage mesh first, then Shift-select a target mesh (or select a target mesh alone).",
        "warn_sel_target_for_cage": "Select a polygon target mesh first to generate a bounding cage.",
        "warn_sel_cage": "Select a polygon cage mesh transform or shape (not the deformed target itself).",
        "warn_no_cage": "No cage mesh is connected to {0}. Select a cage mesh and click 'Set Cage'.",
        "warn_no_target": "No target mesh is connected to {0}.",
        "warn_no_rest": "No stored rest cage points found on {0}. Click 'Rebind' first.",
        "warn_node_missing": "Node '{0}' no longer exists. Refreshing list.",
        "warn_preset_skipped": "Preset skipped locked or connected attributes: {0}",
        "warn_disp_blocked": "Could not modify display overrides on '{0}' (locked or driven by a display layer).",
        "warn_missing": "Plugin '{0}' could not be loaded for Maya {1}. Build it with 'python build.py' or check MAYA_PLUG_IN_PATH.",
        "warn_missing_mvc": "Plugin 'cageDeformerMVC' is not installed. Drag and drop CageMVC's install.mel into the Maya viewport or check MAYA_PLUG_IN_PATH.",
        "msg_created": "Created {0}: {1}",
        "msg_cage_gen": "Generated cage '{0}' ({1}x{1}x{1}) for '{2}'.",
        "msg_cage_disp": "Cage '{0}' display mode: {1}",
        "msg_rebound": "Rebound rest cage for {0}",
        "msg_cage_reset": "Restored cage '{0}' to stored rest pose.",
        "msg_cage_set": "Connected {0} as cage for {1}",
        "msg_edit_cage": "Vertex mode enabled on '{0}'. Select and move/rotate/scale cage vertices.",
        "msg_sel_target": "Selected target mesh '{0}'.",
        "msg_sample_opened": "Opened sample '{0}'. Scrub timeline to view animation, or use Samples -> Unkey Sample Handles to pose freely.",
        "msg_keys_released": "Cleared animation keys on {0} sample handle(s) at frame {1}.",
        "menu_create": "CageDeformer",
        "menu_samples": "Samples",
        "menu_unkey_sample": "Unkey Sample Handles (Free Pose)",
        "menu_help": "Help",
        "menu_help_guide": "Usage Guide...",
        "help_win_title": "Cage Deformer - Usage Guide",
        "close": "Close",
        "help_detail": (
            "Cage Deformer - Usage Guide\n"
            "===========================\n\n"
            "1. Creating a Deformer\n"
            "  - First select the polygon cage mesh enclosing (or surrounding) the target.\n"
            "  - Shift-select the target mesh to deform last.\n"
            "  - Click 'Create cageDeformer', 'Create cageDeformerARAP', or 'Create cageDeformerMVC'.\n\n"
            "2. How to Deform (IMPORTANT)\n"
            "  - Click 'Edit Cage Vertices (F9)' on the deformer card, OR press F9\n"
            "    (right-click cage -> Vertex) to enter Component Mode on the cage.\n"
            "  - Select one or more cage vertices and move (W), rotate (E), or scale (R) them.\n"
            "  - Moving the entire cage in Object Mode (F8) only moves it rigidly\n"
            "    (and has no effect when World Mode is OFF in cageDeformerMVC).\n"
            "  - You can also attach Maya clusters, lattices, or joints to the cage mesh\n"
            "    to animate or rig the deformation.\n\n"
            "3. Deformer Types\n"
            "  - cageDeformer: Direct cage deformation (face/edge/vertex/vface, MVC, or MLS).\n"
            "  - cageDeformerARAP: Adds As-Rigid-As-Possible volumetric regularization.\n"
            "  - cageDeformerMVC: Python Mean Value Coordinates (requires CageMVC plugin).\n\n"
            "4. Parameters\n"
            "  - Envelope: Overall blend factor (0 = undeformed, 1 = full deformation).\n"
            "  - World Mode (MVC): Evaluate cage in world space (ON) or local object space (OFF).\n"
            "  - Cage Mode: Element decomposition (face/edge/vertex/vface), MVC, or MLS.\n"
            "  - Blend Mode: Transformation interpolation (expSO+expSym, expSE+expSym,\n"
            "    logmatrix3/4, quat+linear, linear).\n"
            "  - Rotation Consistency: Ensures continuous rotation interpolation across elements.\n"
            "  - Frechet Sum: Uses iterative Frechet averaging for rotations.\n"
            "  - Symmetrise Face: Splits polygon faces symmetrically into tetrahedra.\n"
            "  - Normalise Cage Tet: Normalises tetrahedron edge scales for stability.\n"
            "  - Weight Mode: inverse distance, cut-off distance, gaussian, or harmonic-cotan.\n"
            "  - Effect Radius / Norm Exponent / Weight Smoothness: Controls falloff radius,\n"
            "    sharpness, and smoothing (set Weight Smoothness to 0.0 for legacy behavior).\n"
            "  - ARAP Iteration / Tet Mode / Constraint Mode / Weight / Radius:\n"
            "    Controls ARAP solver iterations and positional constraint strength.\n"
            "  - Rebind: Stores the current cage vertex positions in restCagePoints (undoable).\n"
            "  - Reset Cage: Moves cage vertices back to the stored restCagePoints.\n\n"
            "5. Tips & Caveats\n"
            "  - Use 'Paint Weights' (or per-card 'Paint') to paint per-vertex deformer influence.\n"
            "  - Newly created deformers store restCagePoints and restGeomMatrix so scenes saved\n"
            "    in a deformed pose reopen cleanly and Rebind can be undone."
        ),
        "confirm_sample": "Open sample scene '{0}'?\nUnsaved changes in the current scene will be lost.",
        "warn_no_sample": "Sample scene not found: {0}",
    },
    "ja": {
        "title": "Cage Deformer",
        "how_title": "使い方",
        "how_body": (
            "1. ケージメッシュを選択し、次に変形対象メッシュを Shift+選択します。\n"
            "2. 下の「作成」ボタンをクリックします。\n"
            "3. 「ケージ頂点を編集 (F9)」を押すか（F9 キー / ケージ右クリック → 頂点）、\n"
            "   ケージの頂点を選択して移動・回転・拡大縮小すると変形します。\n"
            "   （※ F8 のオブジェクトモードでケージ全体を動かすと剛体移動になります）"
        ),
        "create_basic": "cageDeformer を作成",
        "create_arap": "cageDeformerARAP を作成",
        "create_mvc": "cageDeformerMVC を作成",
        "paint": "ウェイトペイント",
        "gen_cage": "簡易ケージ生成",
        "open_sample_btn": "サンプルシーンを開く",
        "refresh": "更新",
        "lang_btn": "EN",
        "edit_cage": "ケージ頂点を編集 (F9)",
        "cage_disp": "ケージ表示切替",
        "sel_target": "対象選択",
        "select": "選択",
        "rebind": "再バインド",
        "reset_cage": "初期形状へ",
        "set_cage": "ケージ設定",
        "paint_card": "ペイント",
        "delete": "削除",
        "sec_basic": "基本設定",
        "sec_weights": "ウェイト設定",
        "sec_arap": "ARAP メッシュ正則化",
        "presets": "プリセット:",
        "p_lie": "Lie (SRL)",
        "p_se": "Screw (SSE)",
        "p_mvc": "MVC",
        "p_rigid": "剛体スムース",
        "p_linear": "高速線形",
        "p_cotan": "Cotan 調和",
        "empty": "シーン内に CageDeformer ノードがありません。",
        "sel_none": "選択中: なし（ケージ → 対象の順に選択、または対象1つを選んで簡易ケージ生成）",
        "sel_one": "選択中: 対象 = {0}（「簡易ケージ生成」を押すか、先にケージを選択）",
        "sel_ready": "準備完了: ケージ = {0}  →  対象 = {1}",
        "card_conn": "ケージ: {0}  →  対象: {1}",
        "warn_sel_create": "ケージメッシュ → 対象メッシュの順に選択してください（対象メッシュ単体でも作成できます）。",
        "warn_sel_target_for_cage": "簡易ケージを作成する対象ポリゴンメッシュを選択してください。",
        "warn_sel_cage": "ケージにするポリゴンメッシュを選択してください（変形対象自身は接続できません）。",
        "warn_no_cage": "{0} にケージメッシュが接続されていません。ケージを選択して「ケージ設定」を押してください。",
        "warn_no_target": "{0} に対象メッシュが接続されていません。",
        "warn_no_rest": "{0} に保存済みの初期ケージ座標がありません。先に「再バインド」を実行してください。",
        "warn_node_missing": "ノード '{0}' は存在しません。一覧を更新します。",
        "warn_preset_skipped": "ロックまたは接続済みのためスキップした属性: {0}",
        "warn_disp_blocked": "'{0}' の表示オーバーライドを変更できませんでした（ロックまたはディスプレイレイヤー接続）。",
        "warn_missing": "プラグイン '{0}' を Maya {1} で読み込めませんでした。'python build.py' でビルドするか MAYA_PLUG_IN_PATH を確認してください。",
        "warn_missing_mvc": "'cageDeformerMVC' プラグインが見つかりません。CageMVC の install.mel をビューポートにドロップするか MAYA_PLUG_IN_PATH を確認してください。",
        "msg_created": "{0} を作成しました: {1}",
        "msg_cage_gen": "'{2}' 用の簡易ケージ '{0}' ({1}x{1}x{1}) を生成しました。",
        "msg_cage_disp": "ケージ '{0}' の表示モード: {1}",
        "msg_rebound": "{0} のケージ初期形状を再バインドしました",
        "msg_cage_reset": "ケージ '{0}' を保存済みの初期形状へ戻しました。",
        "msg_cage_set": "{0} を {1} のケージに接続しました",
        "msg_edit_cage": "'{0}' を頂点選択モードに切り替えました。頂点を選んで移動・回転・拡大縮小してください。",
        "msg_sel_target": "対象メッシュ '{0}' を選択しました。",
        "msg_sample_opened": "サンプル '{0}' を開きました。タイムラインでアニメーションを確認できます。自由に編集する場合は「サンプル → サンプルのキー解除」を使用してください。",
        "msg_keys_released": "フレーム {1} でサンプルハンドル {0} 個のキーを解除しました。",
        "menu_create": "CageDeformer",
        "menu_samples": "サンプル",
        "menu_unkey_sample": "サンプルのキー解除（自由変形）",
        "menu_help": "ヘルプ",
        "menu_help_guide": "使い方ガイド...",
        "help_win_title": "Cage Deformer - 使い方ガイド",
        "close": "閉じる",
        "help_detail": (
            "Cage Deformer - 使い方ガイド\n"
            "============================\n\n"
            "1. デフォーマの作成\n"
            "  - 最初に変形対象を包むポリゴンケージメッシュを選択します。\n"
            "  - 次に Shift キーを押しながら変形対象メッシュを選択します。\n"
            "  - 「cageDeformer を作成」「cageDeformerARAP を作成」「cageDeformerMVC を作成」を押します。\n\n"
            "2. 変形操作の方法（重要）\n"
            "  - ノードカードの「ケージ頂点を編集 (F9)」ボタンを押すか、F9 キー\n"
            "    （ケージ右クリック → 頂点）で頂点コンポーネントモードに切り替えます。\n"
            "  - ケージの頂点を選んで移動 (W)・回転 (E)・拡大縮小 (R) すると対象が変形します。\n"
            "  - オブジェクトモード (F8) でケージ全体を移動すると剛体移動になります\n"
            "    （cageDeformerMVC で World Mode がオフの場合は動きません）。\n"
            "  - ケージにクラスター、ラティス、ジョイント等を設定してアニメーションさせることもできます。\n\n"
            "3. デフォーマの種類\n"
            "  - cageDeformer: 直接ケージ変形（face/edge/vertex/vface、MVC、MLS）。\n"
            "  - cageDeformerARAP: As-Rigid-As-Possible 正則化を加えた変形。\n"
            "  - cageDeformerMVC: Python 版 Mean Value Coordinates（CageMVC プラグインが必要）。\n\n"
            "4. 主なパラメータ\n"
            "  - Envelope: 全体の適用率（0 = 元形状、1 = 最大変形）。\n"
            "  - World Mode (MVC): ワールド空間 (ON) またはローカル空間 (OFF) で評価します。\n"
            "  - Cage Mode: ケージ要素の分解法（face/edge/vertex/vface）、MVC、MLS。\n"
            "  - Blend Mode: 変換行列の補間方式（expSO+expSym, expSE+expSym, logmatrix3/4, quat+linear, linear）。\n"
            "  - Rotation Consistency: 要素間で回転補間が連続になるよう符号・分岐を整えます。\n"
            "  - Frechet Sum: 回転の反復フレシェ平均を使用します。\n"
            "  - Symmetrise Face: 多角形面を対称に四面体分割します。\n"
            "  - Normalise Cage Tet: 四面体エッジ長を正規化して安定性を高めます。\n"
            "  - Weight Mode: inverse（逆距離）、cut-off（半径減衰）、gaussian（ガウシアン）、harmonic-cotan（調和ウェイト）。\n"
            "  - Effect Radius / Norm Exponent / Weight Smoothness: 影響半径・減衰指数・平滑化係数（0.0 で従来挙動）。\n"
            "  - ARAP Iteration / Tet Mode / Constraint Mode / Weight / Radius:\n"
            "    ARAP ソルバーの反復回数や拘束の強さを調整します。\n"
            "  - 再バインド: 現在のケージ形状を restCagePoints に保存して初期状態として再登録します（Ctrl+Z 対応）。\n"
            "  - 初期形状へ: ケージ頂点を保存済みの restCagePoints に戻します。\n\n"
            "5. 注意点\n"
            "  - 「ウェイトペイント」（または各カードの「ペイント」）で頂点ごとの影響度を塗ることができます。\n"
            "  - UI から作成・再バインドしたノードは restCagePoints / restGeomMatrix をシーン内に保持します。"
        ),
        "confirm_sample": "サンプルシーン '{0}' を開きますか？\n現在のシーンの未保存の変更は失われます。",
        "warn_no_sample": "サンプルシーンが見つかりません: {0}",
    },
}

_ANN = {
    "en": {
        "refresh": "Reload the list of cage deformer nodes in the current scene.",
        "lang_btn": "Switch UI language between English and Japanese.",
        "help_btn": "Open the detailed usage and parameter guide.",
        "create_basic": "Create a cageDeformer node (select cage mesh first, then Shift-select target mesh).",
        "create_arap": "Create a cageDeformerARAP node with ARAP regularization (select cage first, then target).",
        "create_mvc": "Create a Python cageDeformerMVC node (requires CageMVC plugin; select cage first, then target).",
        "paint": "Open the Paint Attributes tool for the deformer's per-vertex weights.",
        "gen_cage": "Generate an X-Ray bounding-box cage around the selected mesh and select [cage, target].",
        "cage_div": "Subdivisions along X/Y/Z for the generated bounding cage.",
        "open_sample_btn": "Open the bundled sample scene to try this deformer.",
        "edit_cage": "Switch the connected cage mesh to Vertex Component Mode (F9) with the Move tool active.",
        "cage_disp": "Cycle connected cage display between X-Ray, Wireframe, and Solid.",
        "sel_target": "Switch back to Object Mode (F8) and select the deformed target mesh.",
        "select": "Select this deformer node in Maya.",
        "rebind": "Store the current cage vertex positions in restCagePoints and rebind (undoable).",
        "reset_cage": "Move the cage vertices back to the stored restCagePoints pose.",
        "set_cage": "Connect the selected polygon mesh as this deformer's cage mesh and rebind (target itself is excluded).",
        "paint_card": "Open the Paint Attributes tool specifically for this deformer node.",
        "delete": "Delete this deformer node from the scene.",
        "p_lie": "Preset: vertex cageMode, expSO+expSym (Lie SRL) blending, inverse-distance weights.",
        "p_se": "Preset: face cageMode, expSE+expSym (Screw SSE) blending, smooth inverse-distance weights.",
        "p_mvc": "Preset: Mean Value Coordinates (MVC) smooth closed-form cage deformation.",
        "p_rigid": "Preset: MLS-RIGID cageMode, expSE+expSym blending, inverse-distance weights.",
        "p_linear": "Preset: fast linear matrix blending with inverse-distance weights.",
        "p_cotan": "Preset: switch weightMode to harmonic-cotan weights.",
        "envelope": "Global blend weight of the deformer (0 = rest pose, 1 = full deformation).",
        "worldMode": "ON: evaluate cage in world space. OFF: local object space (moving cage transform has no effect).",
        "cageMode": "How cage deformation is parameterized: face/edge/vertex/vface, MVC, or MLS.",
        "blendMode": "Matrix interpolation method (expSO+expSym, expSE+expSym, logmatrix3/4, quat+linear, linear).",
        "rotationConsistency": "Keep rotation interpolation consistent across cage elements to avoid sudden flips.",
        "frechetSum": "Use iterative Frechet averaging when blending rotations.",
        "symmetricFace": "Symmetrically decompose cage faces into tetrahedra.",
        "normaliseTet": "Normalise rest cage tetrahedron edge lengths for numerical stability.",
        "weightMode": "Weight falloff: inverse distance, cut-off radius, gaussian, or harmonic-cotan.",
        "effectRadius": "Maximum influence radius used in cut-off and gaussian weight modes.",
        "normExponent": "Exponent controlling how sharply weights decay with distance.",
        "weightSmoothness": "Softening factor relative to cage spacing/mesh scale (0 = legacy unsoftened weights).",
        "normaliseWeight": "ON: normalise per-element weights so they sum to 1 (or smooth coverage in local modes).",
        "areaWeighted": "Weight each cage element proportionally to its surface area.",
        "positiveWeight": "Clamp negative weights to zero.",
        "neighbourWeighting": "Smooth/couple weights across neighbouring mesh vertices.",
        "iteration": "Number of local-global ARAP solver iterations per evaluation.",
        "tetMode": "Tetrahedral element type used for ARAP regularization.",
        "constraintMode": "How target vertices are constrained during ARAP solve (neighbour or closestPt).",
        "constraintWeight": "Stiffness of positional constraints relative to ARAP rigidity.",
        "constraintRadius": "Influence radius for ARAP positional constraints.",
        "translationWeight": "Balance between translation and rotation preservation in ARAP.",
        "blendMode_mvc": "Enable (MVC) or bypass (off) Mean Value Coordinates deformation.",
    },
    "ja": {
        "refresh": "シーン内の CageDeformer ノード一覧を更新します。",
        "lang_btn": "UI 表示言語を英語 / 日本語で切り替えます。",
        "help_btn": "詳しい使い方とパラメータ解説ウィンドウを開きます。",
        "create_basic": "cageDeformer ノードを作成します（ケージ → 対象メッシュの順に選択）。",
        "create_arap": "ARAP 正則化付きの cageDeformerARAP ノードを作成します（ケージ → 対象の順に選択）。",
        "create_mvc": "Python 版 cageDeformerMVC を作成します（要 CageMVC プラグイン、ケージ → 対象の順に選択）。",
        "paint": "対象メッシュのデフォーマウェイトをペイントするツールを開きます。",
        "gen_cage": "選択メッシュを囲む X-Ray 表示の簡易ケージを作成し、[ケージ, 対象] を選択します。",
        "cage_div": "簡易ケージの X/Y/Z 分割数。",
        "open_sample_btn": "同梱のサンプルシーンを開きます。",
        "edit_cage": "接続されたケージメッシュを頂点コンポーネントモード (F9) にして移動ツールに切り替えます。",
        "cage_disp": "接続ケージの表示を X-Ray / ワイヤーフレーム / ソリッドで切り替えます。",
        "sel_target": "オブジェクトモード (F8) に戻って変形対象メッシュを選択します。",
        "select": "このデフォーマノードを選択します。",
        "rebind": "現在のケージ頂点位置を restCagePoints に保存して再バインドします（Ctrl+Z で戻せます）。",
        "reset_cage": "ケージ頂点を保存済みの初期形状（restCagePoints）へ戻します。",
        "set_cage": "選択中のポリゴンメッシュをケージに接続して再バインドします（対象自身は除外）。",
        "paint_card": "このデフォーマノードのウェイトペイントツールを開きます。",
        "delete": "このデフォーマノードをシーンから削除します。",
        "p_lie": "プリセット: vertex モード + expSO+expSym (Lie SRL) 補間 + 逆距離ウェイト。",
        "p_se": "プリセット: face モード + expSE+expSym (Screw SSE) 補間 + 平滑化逆距離ウェイト。",
        "p_mvc": "プリセット: Mean Value Coordinates (MVC) による滑らかなケージ変形。",
        "p_rigid": "プリセット: MLS-RIGID モード + expSE+expSym 補間 + 逆距離ウェイト。",
        "p_linear": "プリセット: 高速な線形補間 + 逆距離ウェイト。",
        "p_cotan": "プリセット: ウェイトモードを harmonic-cotan に設定します。",
        "envelope": "デフォーマ全体の適用率（0 = 変形なし、1 = 最大変形）。",
        "worldMode": "ON: ワールド空間で評価。OFF: ローカル空間（ケージ全体のトランスフォーム移動は反映されません）。",
        "cageMode": "ケージ変形の要素分解方式（face/edge/vertex/vface、MVC、MLS）。",
        "blendMode": "変換行列の補間方式（expSO+expSym、expSE+expSym、logmatrix3/4、quat+linear、linear）。",
        "rotationConsistency": "要素間の回転補間の整合性を保ち、急な反転を抑えます。",
        "frechetSum": "回転の合成に反復フレシェ平均を使用します。",
        "symmetricFace": "ケージの面を対称に四面体へ分割します。",
        "normaliseTet": "数値安定性のためケージ四面体の辺長を正規化します。",
        "weightMode": "ウェイト方式: inverse（逆距離）、cut-off（半径減衰）、gaussian、harmonic-cotan。",
        "effectRadius": "cut-off / gaussian モードでの影響半径。",
        "normExponent": "距離に対するウェイト減衰の鋭さを決める指数。",
        "weightSmoothness": "ケージ間隔・メッシュサイズに対する平滑化係数（0 で従来の尖った逆距離挙動）。",
        "normaliseWeight": "ON: 要素ウェイトを正規化します（局所モードでは滑らかなカバレッジ正規化）。",
        "areaWeighted": "ケージ要素の面積に比例して重み付けします。",
        "positiveWeight": "負のウェイトを 0 にクランプします。",
        "neighbourWeighting": "隣接頂点を用いてウェイトを平滑化します。",
        "iteration": "ARAP ソルバーの反復回数。",
        "tetMode": "ARAP 正則化に使用する四面体要素の種類。",
        "constraintMode": "ARAP 計算時の拘束方式（neighbour / closestPt）。",
        "constraintWeight": "ARAP 剛性に対する位置拘束の重み。",
        "constraintRadius": "ARAP 位置拘束の影響半径。",
        "translationWeight": "ARAP における並進と回転のバランス。",
        "blendMode_mvc": "Mean Value Coordinates 変形の有効 (MVC) / 無効 (off) を切り替えます。",
    },
}

_LBL = {
    "en": {
        "cage_div": "Divisions",
        "envelope": "Envelope",
        "worldMode": "World Mode",
        "cageMode": "Cage Mode",
        "blendMode": "Blend Mode",
        "blendMode_mvc": "Enable / Off",
        "rotationConsistency": "Rotation Consistency",
        "frechetSum": "Frechet Sum",
        "symmetricFace": "Symmetrise Face",
        "normaliseTet": "Normalise Cage Tet",
        "weightMode": "Weight Mode",
        "effectRadius": "Effect Radius",
        "normExponent": "Norm Exponent",
        "weightSmoothness": "Weight Smoothness",
        "normaliseWeight": "Normalise Weight",
        "areaWeighted": "Area Weight",
        "positiveWeight": "Positive Weight",
        "neighbourWeighting": "Neighbour Weighting",
        "iteration": "Iteration",
        "tetMode": "Tet Mode",
        "constraintMode": "Constraint Mode",
        "constraintWeight": "Constraint Weight",
        "constraintRadius": "Constraint Radius",
        "translationWeight": "Translation Weight",
    },
    "ja": {
        "cage_div": "分割数",
        "envelope": "エンベロープ",
        "worldMode": "ワールド空間",
        "cageMode": "ケージ方式",
        "blendMode": "補間方式",
        "blendMode_mvc": "有効 / 無効",
        "rotationConsistency": "回転整合性",
        "frechetSum": "フレシェ平均",
        "symmetricFace": "面の対称分割",
        "normaliseTet": "四面体の正規化",
        "weightMode": "ウェイト方式",
        "effectRadius": "影響半径",
        "normExponent": "減衰指数",
        "weightSmoothness": "平滑化",
        "normaliseWeight": "ウェイト正規化",
        "areaWeighted": "面積重み",
        "positiveWeight": "非負クランプ",
        "neighbourWeighting": "隣接平滑化",
        "iteration": "反復回数",
        "tetMode": "四面体要素",
        "constraintMode": "拘束方式",
        "constraintWeight": "拘束の重み",
        "constraintRadius": "拘束半径",
        "translationWeight": "並進の重み",
    },
}


def _script_dir():
    try:
        return os.path.dirname(os.path.abspath(__file__))
    except Exception:
        return ""


def _maya_version():
    try:
        v = cmds.about(version=True)
        return str(v).split()[0]
    except Exception:
        return ""


def _add_local_plugin_paths():
    base = _script_dir()
    if not base:
        return []
    root = os.path.dirname(base) if os.path.basename(base).lower() == str("scripts") else base
    ver = _maya_version()
    candidates = [os.path.join(root, str("plug-ins"), str(ver))] if ver else []
    candidates += [os.path.join(root, str("plug-ins")), root]
    existing = [p for p in candidates if os.path.isdir(p)]
    env_key = str("MAYA_PLUG_IN_PATH")
    parts = [p for p in os.environ.get(env_key, str("")).split(os.pathsep) if p]
    changed = False
    for p in existing:
        if p not in parts:
            parts.insert(0, p)
            changed = True
    if changed:
        os.environ[env_key] = os.pathsep.join(parts)
    return existing


def _ensure_plugin_loaded(plugin_name, quiet=False):
    candidates = [plugin_name, plugin_name + ".py"]
    for c in candidates:
        try:
            if cmds.pluginInfo(c, query=True, loaded=True):
                return True
        except Exception:
            pass
    paths = _add_local_plugin_paths()
    try:
        cmds.loadPlugin(plugin_name, quiet=True)
        return True
    except Exception:
        pass
    exts = (".mll", ".bundle", ".so", ".py")
    for d in paths:
        for ext in exts:
            fp = os.path.join(d, str(plugin_name + ext))
            if os.path.isfile(fp):
                try:
                    cmds.loadPlugin(fp, quiet=True)
                    return True
                except Exception:
                    pass
    if not quiet:
        lang = _get_lang()
        if plugin_name == "cageDeformerMVC":
            cmds.warning(_TEXT[lang]["warn_missing_mvc"])
        else:
            cmds.warning(_TEXT[lang]["warn_missing"].format(plugin_name, _maya_version()))
    return False


def _get_lang():
    if cmds.optionVar(exists=OPT_LANG):
        val = cmds.optionVar(query=OPT_LANG)
        if val in _TEXT:
            return val
    try:
        ui_lang = cmds.about(uiLanguage=True)
        if ui_lang and str(ui_lang).lower().startswith("ja"):
            return "ja"
    except Exception:
        pass
    return "en"


def _get_mesh_shape(node):
    if not node:
        return None
    if "." in node:
        node = (cmds.ls(node, long=True, objectsOnly=True) or [node.split(".", 1)[0]])[0]
    if not cmds.objExists(node):
        return None
    if cmds.nodeType(node) == "mesh":
        return node
    shapes = cmds.listRelatives(node, shapes=True, noIntermediate=True, type="mesh", fullPath=True) or []
    if shapes:
        return shapes[0]
    shapes = cmds.listRelatives(node, shapes=True, type="mesh", fullPath=True) or []
    return shapes[0] if shapes else None


def _bbox_diag(node, default=20.0):
    if not node or not cmds.objExists(node):
        return default
    try:
        b = cmds.exactWorldBoundingBox(node)
        d = sum((b[i + 3] - b[i]) ** 2 for i in range(3)) ** 0.5
        return max(1e-3, d)
    except Exception:
        return default


def _set_if_free(plug, value):
    if not cmds.objExists(plug):
        return False
    try:
        if not cmds.getAttr(plug, settable=True):
            return False
        cmds.setAttr(plug, value)
        return True
    except Exception:
        return False


def _store_rest_cage(node, cage_shape=None):
    """Persist cage rest vertex positions & target world matrix for undoable Rebind & posed reopen."""
    if not node or not cmds.objExists(node):
        return False
    ok = False
    if cmds.objExists(node + ".restCagePoints"):
        if not cage_shape:
            conns = cmds.listConnections(node + ".cageMesh", source=True, destination=False, shapes=True) or []
            cage_shape = _get_mesh_shape(conns[0]) if conns else None
        if cage_shape and cmds.objExists(cage_shape):
            n = int(cmds.polyEvaluate(cage_shape, vertex=True) or 0)
            if n > 0:
                is_world = True
                if cmds.objExists(node + ".worldMode"):
                    try:
                        is_world = bool(cmds.getAttr(node + ".worldMode"))
                    except Exception:
                        is_world = True
                flat = cmds.xform("{0}.vtx[0:{1}]".format(cage_shape, n - 1), q=True, ws=is_world, os=not is_world, t=True)
                pts = [(flat[i], flat[i + 1], flat[i + 2], 1.0) for i in range(0, len(flat), 3)]
                cmds.setAttr(node + ".restCagePoints", len(pts), *pts, type="pointArray")
                ok = True
    if cmds.objExists(node + ".restGeomMatrix"):
        geoms = cmds.deformer(node, query=True, geometry=True) or []
        for idx, g in enumerate(geoms):
            parents = cmds.listRelatives(g, parent=True, fullPath=True) or []
            tr = parents[0] if parents else g
            if cmds.objExists(tr + ".worldMatrix[0]"):
                mat = cmds.getAttr(tr + ".worldMatrix[0]")
                cmds.setAttr("{0}.restGeomMatrix[{1}]".format(node, idx), mat, type="matrix")
    return ok


def _get_selected_transforms():
    return cmds.ls(selection=True, type="transform", long=False) or []


def _notify(msg):
    try:
        if not cmds.about(batch=True):
            cmds.inViewMessage(amg=msg, pos="topCenter", fade=True, fadeStayTime=1800)
    except Exception:
        pass
    print(msg)


def _safe_attr_ctrl(node, attr, label, ann=""):
    plug = "{0}.{1}".format(node, attr)
    if cmds.objExists(plug):
        if ann:
            cmds.attrControlGrp(label=label, attribute=plug, annotation=ann)
        else:
            cmds.attrControlGrp(label=label, attribute=plug)


def _safe_slider(node, attr, label, mn, mx, ann="", field_min=None, field_max=None):
    plug = "{0}.{1}".format(node, attr)
    if cmds.objExists(plug):
        cur = None
        try:
            cur = float(cmds.getAttr(plug))
        except Exception:
            cur = None
        top = max(mx, cur * 1.5) if (cur is not None and cur > mx) else mx
        kw = {
            "label": label,
            "attribute": plug,
            "minValue": mn,
            "maxValue": top,
            "columnWidth3": (165, 65, 155),
        }
        if field_min is not None:
            kw["fieldMinValue"] = field_min
        if field_max is not None:
            kw["fieldMaxValue"] = field_max
        if ann:
            kw["annotation"] = ann
        cmds.attrFieldSliderGrp(**kw)


class UI_CageDeformer(object):
    uiID = "CageDeformer"
    title = "CageDeformerPlugin"

    def __init__(self):
        self.lang = _get_lang()
        self._childLayout = None
        self._how_collapsed = False
        self._sel_status_ctrl = None
        self._cage_div_menu = None
        self._refresh_pending = False
        self._lang_pending = False
        self._collapsed_cards = {}
        self._cards = {}
        for dtype in DEFORMER_TYPES:
            _ensure_plugin_loaded(dtype, quiet=True)
        if not cmds.about(batch=True):
            self._build_window()

    def _require_node(self, node):
        if not node or not cmds.objExists(node):
            cmds.warning(self._tr("warn_node_missing").format(node))
            self.updateUI()
            return False
        return True

    def _resolve_create_selection(self):
        meshes = [m for m in (cmds.ls(selection=True, type="transform", long=True) or []) if _get_mesh_shape(m)]
        if not meshes:
            return None, None, "none"
        if len(meshes) == 1:
            return None, meshes[0], "one"
        return meshes[-2], meshes[-1], "ready"

    def _tr(self, key):
        return _TEXT[self.lang][key]

    def _ann(self, key):
        return _ANN[self.lang][key]

    def _lbl(self, key):
        return _LBL[self.lang][key]

    def getHelpText(self):
        return self._tr("help_detail")

    def showHelp(self):
        text = self.getHelpText()
        if cmds.about(batch=True):
            return text
        help_id = self.uiID + "HelpWin"
        if cmds.window(help_id, exists=True):
            cmds.deleteUI(help_id)
        win = cmds.window(help_id, title=self._tr("help_win_title"), widthHeight=(560, 520), sizeable=True)
        form = cmds.formLayout(numberOfDivisions=100)
        sf = cmds.scrollField(editable=False, wordWrap=True, text=text)
        btn = cmds.button(
            label=self._tr("close"),
            height=26,
            command=lambda _x, wid=help_id: cmds.deleteUI(wid) if cmds.window(wid, exists=True) else None,
        )
        cmds.formLayout(
            form,
            edit=True,
            attachForm=[
                (sf, "top", 6), (sf, "left", 6), (sf, "right", 6),
                (btn, "left", 6), (btn, "right", 6), (btn, "bottom", 6),
            ],
            attachControl=[(sf, "bottom", 6, btn)],
        )
        cmds.showWindow(win)
        return text

    def _build_window(self):
        if cmds.window(self.uiID, exists=True):
            cmds.deleteUI(self.uiID)
        win = cmds.window(
            self.uiID,
            title=self._tr("title"),
            menuBar=True,
            widthHeight=(480, 680),
            sizeable=True,
        )
        cmds.menu(label=self._tr("menu_create"), tearOff=True)
        for dtype in DEFORMER_TYPES:
            ann_key = "create_basic" if dtype == "cageDeformer" else "create_arap"
            cmds.menuItem(label=dtype, annotation=self._ann(ann_key), command=lambda _x, dt=dtype: self.initPlugin(dt))
        cmds.menuItem(divider=True)
        cmds.menuItem(label="cageDeformerMVC", annotation=self._ann("create_mvc"), command=lambda _x: self.initPlugin("cageDeformerMVC"))
        self._build_samples_menu()
        cmds.menu(label=self._tr("menu_help"), helpMenu=True, tearOff=True)
        cmds.menuItem(label=self._tr("menu_help_guide"), annotation=self._ann("help_btn"), command=lambda _x: self.showHelp())

        self._root = cmds.formLayout(numberOfDivisions=100)
        self._header = cmds.columnLayout(adjustableColumn=True, rowSpacing=4)
        with_parent = self._header
        cmds.setParent(with_parent)
        cmds.rowLayout(numberOfColumns=4, adjustableColumn=1, columnAttach=[(1, "both", 2), (2, "both", 2), (3, "both", 2), (4, "both", 2)])
        cmds.text(label="<b>Cage Deformer</b>  (Maya 2014–2027)", align="left")
        cmds.button(label=self._tr("refresh"), width=72, annotation=self._ann("refresh"), command=lambda _x: self.updateUI())
        cmds.button(label=self._tr("lang_btn"), width=64, annotation=self._ann("lang_btn"), command=lambda _x: self._toggle_lang())
        cmds.button(label="?", width=28, annotation=self._ann("help_btn"), command=lambda _x: self.showHelp())
        cmds.setParent(with_parent)

        cmds.frameLayout(
            label=self._tr("how_title"),
            collapsable=True,
            collapse=self._how_collapsed,
            collapseCommand=lambda: setattr(self, "_how_collapsed", True),
            expandCommand=lambda: setattr(self, "_how_collapsed", False),
            marginWidth=6,
            marginHeight=4,
        )
        cmds.text(label=self._tr("how_body"), align="left")
        cmds.setParent(with_parent)

        self._sel_status_ctrl = cmds.text(label="", align="left")
        self.updateSelectionStatus()

        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(280, 155))
        cmds.button(label=self._tr("gen_cage"), height=24, annotation=self._ann("gen_cage"), command=lambda _x: self.createBoundingCage())
        self._cage_div_menu = cmds.optionMenu(label=self._lbl("cage_div"), annotation=self._ann("cage_div"))
        cmds.menuItem(label="1x1x1")
        cmds.menuItem(label="2x2x2")
        cmds.menuItem(label="3x3x3")
        cmds.optionMenu(self._cage_div_menu, edit=True, select=2)
        cmds.setParent(with_parent)

        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(220, 220))
        cmds.button(
            label=self._tr("create_basic"),
            height=28,
            backgroundColor=(0.24, 0.42, 0.56),
            annotation=self._ann("create_basic"),
            command=lambda _x: self.initPlugin("cageDeformer"),
        )
        cmds.button(
            label=self._tr("create_arap"),
            height=28,
            backgroundColor=(0.28, 0.48, 0.40),
            annotation=self._ann("create_arap"),
            command=lambda _x: self.initPlugin("cageDeformerARAP"),
        )
        cmds.setParent(with_parent)

        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(220, 220))
        cmds.button(label=self._tr("create_mvc"), annotation=self._ann("create_mvc"), command=lambda _x: self.initPlugin("cageDeformerMVC"))
        cmds.button(label=self._tr("paint"), annotation=self._ann("paint"), command=lambda _x: self._paint_weights())
        cmds.setParent(with_parent)

        cmds.separator(style="in", height=8)
        cmds.setParent(self._root)

        self._scroll = cmds.scrollLayout(childResizable=True, horizontalScrollBarThickness=0)
        self._parentLayout = cmds.columnLayout(adjustableColumn=True, rowSpacing=6)
        self.createUISet()

        cmds.formLayout(
            self._root,
            edit=True,
            attachForm=[
                (self._header, "top", 6), (self._header, "left", 6), (self._header, "right", 6),
                (self._scroll, "left", 4), (self._scroll, "right", 4), (self._scroll, "bottom", 6),
            ],
            attachControl=[(self._scroll, "top", 4, self._header)],
        )
        if not cmds.about(batch=True):
            for ev, cb in (
                ("SelectionChanged", lambda: self._on_selection_changed()),
                ("SceneOpened", lambda: self._on_scene_changed()),
                ("NewSceneOpened", lambda: self._on_scene_changed()),
                ("Undo", lambda: self.updateUI()),
                ("Redo", lambda: self.updateUI()),
                ("NameChanged", lambda: self.updateUI()),
            ):
                try:
                    cmds.scriptJob(event=[ev, cb], parent=win, protected=True)
                except Exception:
                    pass
        cmds.showWindow(win)

    def _on_selection_changed(self):
        self.updateSelectionStatus()
        self._sync_cards()

    def _sync_cards(self):
        if cmds.about(batch=True) or not self._cards:
            return
        types = set(DEFORMER_TYPES + ["cageDeformerMVC"])
        active = set()
        for s in cmds.ls(selection=True, long=True, objectsOnly=True) or []:
            try:
                near = (cmds.listHistory(s, pruneDagObjects=True) or []) + (cmds.listHistory(s, future=True, pruneDagObjects=True) or [])
            except Exception:
                near = []
            for h in near:
                if cmds.objExists(h) and cmds.nodeType(h) in types:
                    active.add(h)
        if active:
            for node, frame in self._cards.items():
                if cmds.frameLayout(frame, exists=True):
                    col = node not in active
                    cmds.frameLayout(frame, edit=True, collapse=col)
                    self._collapsed_cards[node] = col

    def _on_scene_changed(self):
        self.updateSelectionStatus()
        self.updateUI()

    def updateSelectionStatus(self):
        cage, target, state = self._resolve_create_selection()
        if state == "none":
            msg = self._tr("sel_none")
        elif state == "one":
            msg = self._tr("sel_one").format(target.rsplit("|", 1)[-1])
        else:
            msg = self._tr("sel_ready").format(cage.rsplit("|", 1)[-1], target.rsplit("|", 1)[-1])
        if not cmds.about(batch=True) and self._sel_status_ctrl:
            try:
                if cmds.text(self._sel_status_ctrl, exists=True):
                    cmds.text(self._sel_status_ctrl, edit=True, label=msg)
            except Exception:
                pass
        return msg

    def _has_samples(self):
        ex_dir = self._examples_dir()
        if not ex_dir or not os.path.isdir(ex_dir):
            return False
        return any(f.lower().endswith(".ma") for f in os.listdir(ex_dir))

    def _toggle_lang(self):
        self.lang = "ja" if self.lang == "en" else "en"
        cmds.optionVar(stringValue=(OPT_LANG, self.lang))
        if cmds.about(batch=True):
            return
        if getattr(self, "_lang_pending", False):
            return
        self._lang_pending = True
        cmds.evalDeferred(self._rebuild_lang_now, lowestPriority=True)

    def _rebuild_lang_now(self):
        self._lang_pending = False
        self._build_window()
        if cmds.window(self.uiID + "HelpWin", exists=True):
            self.showHelp()

    def _examples_dir(self):
        try:
            return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), str("examples"))
        except Exception:
            return ""

    def _build_samples_menu(self):
        ex_dir = self._examples_dir()
        if not ex_dir or not os.path.isdir(ex_dir):
            return
        files = sorted(f for f in os.listdir(ex_dir) if f.lower().endswith(".ma"))
        if not files:
            return
        cmds.menu(label=self._tr("menu_samples"), tearOff=True)
        for fname in files:
            cmds.menuItem(label=fname, command=lambda _x, fn=fname: self.loadSampleScene(fn))
        cmds.menuItem(divider=True)
        cmds.menuItem(label=self._tr("menu_unkey_sample"), command=lambda _x: self.releaseSampleKeys())

    def releaseSampleKeys(self):
        handles = []
        for dtype in DEFORMER_TYPES + ["cageDeformerMVC"]:
            for n in (cmds.ls(type=dtype) or []):
                c = self._get_cage_transform(n)
                if c:
                    handles.append(c)
        for n in (cmds.ls(type="transform") or []):
            short = n.rsplit("|", 1)[-1]
            if short.endswith("_Handle") or "Cage_Handle" in short or short.endswith("_cage"):
                if n not in handles:
                    handles.append(n)
        handles = [h for h in handles if cmds.objExists(h)]
        if not handles:
            return 0
        t0 = cmds.playbackOptions(query=True, minTime=True)
        cmds.undoInfo(openChunk=True)
        try:
            cmds.currentTime(t0)
            cmds.cutKey(handles, clear=True)
            cmds.select(handles[0], replace=True)
        finally:
            cmds.undoInfo(closeChunk=True)
        _notify(self._tr("msg_keys_released").format(len(handles), t0))
        return len(handles)

    def loadSampleScene(self, filename=None, force=False):
        ex_dir = self._examples_dir()
        if not ex_dir or not os.path.isdir(ex_dir):
            cmds.warning(self._tr("warn_no_sample").format(filename or "examples/"))
            return None
        if filename is None:
            files = sorted(f for f in os.listdir(ex_dir) if f.lower().endswith(".ma"))
            if not files:
                cmds.warning(self._tr("warn_no_sample").format("*.ma"))
                return None
            filename = files[0]
        sample_path = os.path.join(ex_dir, str(filename))
        if not os.path.isfile(sample_path):
            cmds.warning(self._tr("warn_no_sample").format(sample_path))
            return None
        for dtype in DEFORMER_TYPES:
            _ensure_plugin_loaded(dtype, quiet=True)
        if not force and not cmds.about(batch=True) and cmds.file(query=True, modified=True):
            res = cmds.confirmDialog(
                title=self._tr("title"),
                message=self._tr("confirm_sample").format(filename),
                button=["OK", "Cancel"],
                defaultButton="OK",
                cancelButton="Cancel",
                dismissString="Cancel",
            )
            if res != "OK":
                return None
        cmds.file(sample_path, open=True, force=True)
        if not cmds.about(batch=True):
            for dtype in DEFORMER_TYPES + ["cageDeformerMVC"]:
                ns = cmds.ls(type=dtype) or []
                if ns:
                    cage_tr = self._get_cage_transform(ns[0])
                    if cage_tr:
                        try:
                            cmds.select(cage_tr, replace=True)
                            cmds.setToolTo("Move")
                        except Exception:
                            pass
                    break
            _notify(self._tr("msg_sample_opened").format(filename))
        if cmds.window(self.uiID, exists=True):
            self.updateUI()
        return sample_path

    def _paint_weights(self, target_node=None):
        deformer_types = DEFORMER_TYPES + ["cageDeformerMVC"]
        loaded_types = []
        for dt in deformer_types:
            try:
                if cmds.pluginInfo(dt, query=True, loaded=True) or cmds.pluginInfo(dt + ".py", query=True, loaded=True):
                    loaded_types.append(dt)
                    cmds.makePaintable(dt, "weights", attrType="multiFloat", shapeMode="deformer")
            except Exception:
                pass
        chosen_dtype, chosen_node = None, None
        if target_node and cmds.objExists(target_node) and cmds.nodeType(target_node) in deformer_types:
            dt = cmds.nodeType(target_node)
            geoms = cmds.deformer(target_node, query=True, geometry=True) or []
            if geoms:
                parents = cmds.listRelatives(geoms[0], parent=True, fullPath=True) or []
                cmds.select(parents[0] if parents else geoms[0], replace=True)
            chosen_dtype, chosen_node = dt, target_node
        if not chosen_node:
            sel = cmds.ls(selection=True, long=True, objectsOnly=True) or []
            for s in sel:
                try:
                    hist = cmds.listHistory(s, pruneDagObjects=True) or []
                except Exception:
                    hist = []
                for h in hist:
                    nt = cmds.nodeType(h)
                    if nt in deformer_types:
                        chosen_dtype, chosen_node = nt, h
                        break
                if chosen_node:
                    break
        if not chosen_node:
            candidates = []
            for dt in loaded_types:
                for n in (cmds.ls(type=dt) or []):
                    candidates.append((dt, n))
            for dt, n in candidates:
                geoms = cmds.deformer(n, query=True, geometry=True) or []
                if geoms:
                    parents = cmds.listRelatives(geoms[0], parent=True, fullPath=True) or []
                    sel_target = parents[0] if parents else geoms[0]
                    cmds.select(sel_target, replace=True)
                    chosen_dtype, chosen_node = dt, n
                    break
        if cmds.about(batch=True):
            return chosen_node
        try:
            if mel.eval('exists "ArtPaintAttrToolOptions"'):
                mel.eval("ArtPaintAttrToolOptions;")
            else:
                mel.eval('artAttrToolScript 3 "";')
            if chosen_dtype and chosen_node:
                try:
                    mel.eval(
                        'if (!`exists "artSetToolAndSelectAttr"`) source "artAttrCreateMenuItems.mel"; '
                        'artSetToolAndSelectAttr("artAttrCtx", "{0}.{1}.weights");'.format(chosen_dtype, chosen_node)
                    )
                except Exception:
                    pass
        except Exception as exc:
            cmds.warning(str(exc))
        return chosen_node

    def createUISet(self):
        cmds.setParent(self._parentLayout)
        self._cards = {}
        self._childLayout = cmds.columnLayout(adjustableColumn=True, rowSpacing=6)
        found = 0
        for dtype in DEFORMER_TYPES + ["cageDeformerMVC"]:
            if not cmds.pluginInfo(dtype, query=True, loaded=True) and not cmds.pluginInfo(dtype + ".py", query=True, loaded=True):
                continue
            nodes = cmds.ls(type=dtype) or []
            for node in nodes:
                found += 1
                self._build_node_card(node, dtype)
        if found == 0:
            cmds.text(label=self._tr("empty"), align="center", height=40)
            if self._has_samples():
                cmds.button(
                    label=self._tr("open_sample_btn"),
                    height=26,
                    annotation=self._ann("open_sample_btn"),
                    command=lambda _x: self.loadSampleScene(),
                )

    def _get_cage_transform(self, node):
        if not node or not cmds.objExists(node):
            return None
        conns = cmds.listConnections(node + ".cageMesh", source=True, destination=False, shapes=True) or []
        if not conns:
            return None
        if cmds.nodeType(conns[0]) == "mesh":
            parents = cmds.listRelatives(conns[0], parent=True, fullPath=True) or []
            return parents[0] if parents else conns[0]
        return (cmds.ls(conns[0], long=True) or [conns[0]])[0]

    def _get_target_transform(self, node):
        if not node or not cmds.objExists(node):
            return None
        geoms = cmds.deformer(node, query=True, geometry=True) or []
        if not geoms:
            return None
        if cmds.nodeType(geoms[0]) == "transform":
            return (cmds.ls(geoms[0], long=True) or [geoms[0]])[0]
        parents = cmds.listRelatives(geoms[0], parent=True, fullPath=True) or []
        return parents[0] if parents else geoms[0]

    def _build_node_card(self, node, dtype):
        cmds.setParent(self._childLayout)
        is_col = self._collapsed_cards.get(node, False)
        card = cmds.frameLayout(
            label="{0}  [{1}]".format(node, dtype),
            collapsable=True,
            collapse=is_col,
            collapseCommand=lambda n=node: self._collapsed_cards.__setitem__(n, True),
            expandCommand=lambda n=node: self._collapsed_cards.__setitem__(n, False),
            marginWidth=6,
            marginHeight=6,
        )
        self._cards[node] = card
        cmds.columnLayout(adjustableColumn=True, rowSpacing=4)

        cage_tr = self._get_cage_transform(node)
        tgt_tr = self._get_target_transform(node)
        tgt_diag = _bbox_diag(tgt_tr, default=20.0)
        cage_lbl = cage_tr.rsplit("|", 1)[-1] if cage_tr else "-"
        tgt_lbl = tgt_tr.rsplit("|", 1)[-1] if tgt_tr else "-"
        cmds.text(label=self._tr("card_conn").format(cage_lbl, tgt_lbl), align="left")

        # Edit cage vertices & display toggle row
        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(280, 140))
        cmds.button(
            label=self._tr("edit_cage"),
            height=26,
            backgroundColor=(0.22, 0.48, 0.42),
            annotation=self._ann("edit_cage"),
            command=lambda _x, n=node: self.editCageVertices(n),
        )
        cmds.button(
            label=self._tr("cage_disp"),
            height=26,
            annotation=self._ann("cage_disp"),
            command=lambda _x, n=node: self.toggleCageDisplay(n),
        )
        cmds.setParent("..")

        # Header buttons
        cmds.rowLayout(numberOfColumns=6, columnWidth6=(58, 48, 72, 76, 86, 56))
        cmds.button(label=self._tr("sel_target"), annotation=self._ann("sel_target"), command=lambda _x, n=node: self.selectTargetMesh(n))
        cmds.button(label=self._tr("select"), annotation=self._ann("select"), command=lambda _x, n=node: cmds.select(n, replace=True) if self._require_node(n) else None)
        cmds.button(label=self._tr("rebind"), annotation=self._ann("rebind"), command=lambda _x, n=node: self.rebindCage(n))
        cmds.button(label=self._tr("reset_cage"), annotation=self._ann("reset_cage"), command=lambda _x, n=node: self.resetCageToRest(n))
        cmds.button(label=self._tr("set_cage"), annotation=self._ann("set_cage"), command=lambda _x, n=node: self.setCage(n))
        cmds.button(label=self._tr("delete"), backgroundColor=(0.52, 0.24, 0.24), annotation=self._ann("delete"), command=lambda _x, n=node: self.deleteNode(n))
        cmds.setParent("..")

        cmds.button(label=self._tr("paint_card"), height=22, annotation=self._ann("paint_card"), command=lambda _x, n=node: self._paint_weights(target_node=n) if self._require_node(n) else None)

        if dtype == "cageDeformerMVC":
            _safe_attr_ctrl(node, "envelope", self._lbl("envelope"), self._ann("envelope"))
            _safe_attr_ctrl(node, "worldMode", self._lbl("worldMode"), self._ann("worldMode"))
            _safe_attr_ctrl(node, "blendMode", self._lbl("blendMode_mvc"), self._ann("blendMode_mvc"))
            cmds.setParent(card)
            cmds.setParent(self._childLayout)
            return

        # Presets
        cmds.rowLayout(numberOfColumns=5, columnWidth5=(74, 82, 92, 82, 92))
        cmds.text(label=self._tr("presets"), align="left")
        if dtype == "cageDeformer":
            cmds.button(label=self._tr("p_mvc"), annotation=self._ann("p_mvc"), command=lambda _x, n=node: self._apply_preset(n, "mvc"))
        else:
            cmds.button(label=self._tr("p_se"), annotation=self._ann("p_se"), command=lambda _x, n=node: self._apply_preset(n, "sse"))
        cmds.button(label=self._tr("p_rigid"), annotation=self._ann("p_rigid"), command=lambda _x, n=node: self._apply_preset(n, "rigid"))
        cmds.button(label=self._tr("p_linear"), annotation=self._ann("p_linear"), command=lambda _x, n=node: self._apply_preset(n, "linear"))
        cmds.button(label=self._tr("p_cotan"), annotation=self._ann("p_cotan"), command=lambda _x, n=node: self._apply_preset(n, "cotan"))
        cmds.setParent("..")

        # Basic section
        cmds.frameLayout(label=self._tr("sec_basic"), collapsable=True, collapse=False, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "envelope", self._lbl("envelope"), self._ann("envelope"))
        _safe_attr_ctrl(node, "cageMode", self._lbl("cageMode"), self._ann("cageMode"))
        _safe_attr_ctrl(node, "blendMode", self._lbl("blendMode"), self._ann("blendMode"))
        _safe_attr_ctrl(node, "rotationConsistency", self._lbl("rotationConsistency"), self._ann("rotationConsistency"))
        _safe_attr_ctrl(node, "frechetSum", self._lbl("frechetSum"), self._ann("frechetSum"))
        _safe_attr_ctrl(node, "symmetricFace", self._lbl("symmetricFace"), self._ann("symmetricFace"))
        _safe_attr_ctrl(node, "normaliseTet", self._lbl("normaliseTet"), self._ann("normaliseTet"))
        cmds.setParent("..")
        cmds.setParent("..")

        # Weights section
        cmds.frameLayout(label=self._tr("sec_weights"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "weightMode", self._lbl("weightMode"), self._ann("weightMode"))
        _safe_slider(node, "effectRadius", self._lbl("effectRadius"), 0.001, max(tgt_diag, 1.0), self._ann("effectRadius"), field_min=0.001, field_max=1e6)
        _safe_slider(node, "normExponent", self._lbl("normExponent"), 0.1, 8.0, self._ann("normExponent"), field_min=0.0, field_max=64.0)
        _safe_slider(node, "weightSmoothness", self._lbl("weightSmoothness"), 0.0, 2.0, self._ann("weightSmoothness"), field_min=0.0, field_max=5.0)
        _safe_attr_ctrl(node, "normaliseWeight", self._lbl("normaliseWeight"), self._ann("normaliseWeight"))
        _safe_attr_ctrl(node, "areaWeighted", self._lbl("areaWeighted"), self._ann("areaWeighted"))
        _safe_attr_ctrl(node, "positiveWeight", self._lbl("positiveWeight"), self._ann("positiveWeight"))
        _safe_attr_ctrl(node, "neighbourWeighting", self._lbl("neighbourWeighting"), self._ann("neighbourWeighting"))
        cmds.setParent("..")
        cmds.setParent("..")

        # ARAP section
        if dtype == "cageDeformerARAP":
            cmds.frameLayout(label=self._tr("sec_arap"), collapsable=True, collapse=False, marginWidth=4, marginHeight=4)
            cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
            _safe_slider(node, "iteration", self._lbl("iteration"), 1, 20, self._ann("iteration"))
            _safe_attr_ctrl(node, "tetMode", self._lbl("tetMode"), self._ann("tetMode"))
            _safe_attr_ctrl(node, "constraintMode", self._lbl("constraintMode"), self._ann("constraintMode"))
            _safe_slider(node, "constraintWeight", self._lbl("constraintWeight"), 1e-10, 100.0, self._ann("constraintWeight"), field_min=0.0, field_max=1e6)
            _safe_slider(node, "constraintRadius", self._lbl("constraintRadius"), 0.001, max(tgt_diag * 0.5, 1.0), self._ann("constraintRadius"), field_min=0.001, field_max=1e6)
            _safe_slider(node, "translationWeight", self._lbl("translationWeight"), 0.0, 1.0, self._ann("translationWeight"), field_min=0.0, field_max=1e6)
            cmds.setParent("..")
            cmds.setParent("..")

        cmds.setParent(self._childLayout)

    def createBoundingCage(self, divisions=None, padding=0.12):
        meshes = [m for m in (cmds.ls(selection=True, type="transform", long=True) or []) if _get_mesh_shape(m)]
        if not meshes:
            cmds.warning(self._tr("warn_sel_target_for_cage"))
            return None
        target = meshes[-1]
        if divisions is None:
            divisions = 2
            if not cmds.about(batch=True) and self._cage_div_menu:
                try:
                    if cmds.optionMenu(self._cage_div_menu, exists=True):
                        val = cmds.optionMenu(self._cage_div_menu, query=True, value=True)
                        divisions = int(str(val).split("x")[0])
                except Exception:
                    divisions = 2
        divisions = max(1, int(divisions))
        bb = cmds.exactWorldBoundingBox(target)
        cx = 0.5 * (bb[0] + bb[3])
        cy = 0.5 * (bb[1] + bb[4])
        cz = 0.5 * (bb[2] + bb[5])
        span = max(bb[3] - bb[0], bb[4] - bb[1], bb[5] - bb[2], 0.2)
        min_thick = max(0.1, span * 0.1)
        w = max((bb[3] - bb[0]) * (1.0 + 2.0 * padding), min_thick)
        h = max((bb[4] - bb[1]) * (1.0 + 2.0 * padding), min_thick)
        d = max((bb[5] - bb[2]) * (1.0 + 2.0 * padding), min_thick)
        short_tgt = target.rsplit("|", 1)[-1]
        cmds.undoInfo(openChunk=True)
        try:
            cage = cmds.polyCube(
                w=w, h=h, d=d,
                sx=divisions, sy=divisions, sz=divisions,
                name="{0}_cage".format(short_tgt),
            )[0]
            cmds.xform(cage, worldSpace=True, translation=(cx, cy, cz))
            cmds.makeIdentity(cage, apply=True, t=True, r=True, s=True)
            cmds.delete(cage, constructionHistory=True)
            try:
                cmds.displaySurface(cage, xRay=True)
            except Exception:
                pass
            cmds.select([cage, target], replace=True)
            self.updateSelectionStatus()
            _notify(self._tr("msg_cage_gen").format(cage, divisions, short_tgt))
            return cage
        finally:
            cmds.undoInfo(closeChunk=True)

    def toggleCageDisplay(self, node):
        if not self._require_node(node):
            return None
        cage_tr = self._get_cage_transform(node)
        if not cage_tr:
            cmds.warning(self._tr("warn_no_cage").format(node))
            return None
        cage_sh = _get_mesh_shape(cage_tr) or cage_tr
        try:
            xr_res = cmds.displaySurface(cage_tr, query=True, xRay=True)
            is_xray = bool(xr_res[0]) if isinstance(xr_res, (list, tuple)) and xr_res else bool(xr_res)
        except Exception:
            is_xray = False
        try:
            ov_en = bool(cmds.getAttr(cage_sh + ".overrideEnabled"))
            ov_sh = bool(cmds.getAttr(cage_sh + ".overrideShading"))
            is_wire = ov_en and (not ov_sh)
        except Exception:
            is_wire = False

        blocked = False
        cmds.undoInfo(openChunk=True)
        try:
            if is_xray:
                mode = "wire"
                try:
                    cmds.displaySurface(cage_tr, xRay=False)
                except Exception:
                    pass
                if not (_set_if_free(cage_sh + ".overrideEnabled", True) and _set_if_free(cage_sh + ".overrideShading", False)):
                    blocked = True
            elif is_wire:
                mode = "solid"
                try:
                    cmds.displaySurface(cage_tr, xRay=False)
                except Exception:
                    pass
                if not (_set_if_free(cage_sh + ".overrideEnabled", False) and _set_if_free(cage_sh + ".overrideShading", True)):
                    blocked = True
            else:
                mode = "xray"
                if not (_set_if_free(cage_sh + ".overrideEnabled", False) and _set_if_free(cage_sh + ".overrideShading", True)):
                    blocked = True
                try:
                    cmds.displaySurface(cage_tr, xRay=True)
                except Exception:
                    pass
        finally:
            cmds.undoInfo(closeChunk=True)
        if blocked:
            cmds.warning(self._tr("warn_disp_blocked").format(cage_tr.rsplit("|", 1)[-1]))
        _notify(self._tr("msg_cage_disp").format(cage_tr.rsplit("|", 1)[-1], mode))
        return mode

    def selectTargetMesh(self, node):
        if not self._require_node(node):
            return None
        tgt_tr = self._get_target_transform(node)
        if not tgt_tr:
            cmds.warning(self._tr("warn_no_target").format(node))
            return None
        cage_tr = self._get_cage_transform(node)
        if cage_tr:
            try:
                cmds.hilite(cage_tr, unHilite=True)
            except Exception:
                pass
        cmds.selectMode(object=True)
        if not cmds.about(batch=True):
            try:
                mel.eval('if (`exists "setSelectMode"`) setSelectMode("objects", "Objects");')
            except Exception:
                pass
        cmds.select(tgt_tr, replace=True)
        _notify(self._tr("msg_sel_target").format(tgt_tr.rsplit("|", 1)[-1]))
        return tgt_tr

    def editCageVertices(self, node):
        if not self._require_node(node):
            return None
        cage_tr = self._get_cage_transform(node)
        if not cage_tr:
            cmds.warning(self._tr("warn_no_cage").format(node))
            return None
        cmds.select(clear=True)
        cmds.hilite(cage_tr, replace=True)
        cmds.selectMode(component=True)
        cmds.selectType(allComponents=False, polymeshVertex=True, vertex=True)
        if not cmds.about(batch=True):
            try:
                mel.eval(
                    'if (`exists "setSelectMode"`) setSelectMode("components", "Components"); '
                    'if (!`exists "doMenuComponentSelection"`) source "dagMenuProc.mel"; '
                    'doMenuComponentSelection("{0}", "vertex");'.format(cage_tr)
                )
            except Exception:
                pass
            try:
                cmds.setToolTo("Move")
            except Exception:
                pass
        _notify(self._tr("msg_edit_cage").format(cage_tr.rsplit("|", 1)[-1]))
        return cage_tr

    def _apply_preset(self, node, preset):
        if not self._require_node(node):
            return
        cur_cgm = None
        if cmds.objExists(node + ".cageMode"):
            try:
                cur_cgm = int(cmds.getAttr(node + ".cageMode"))
            except Exception:
                cur_cgm = None
        fallback_cgm = 0 if cmds.nodeType(node) == "cageDeformerARAP" else 2
        presets = {
            "lie": (("cageMode", 2), ("blendMode", 0), ("weightMode", 0)),
            "sse": (("cageMode", 0), ("blendMode", 1), ("weightMode", 0)),
            "mvc": (("cageMode", 8),),
            "rigid": (("cageMode", 18), ("blendMode", 1), ("weightMode", 0)),
            "linear": (
                (("cageMode", fallback_cgm),) if cur_cgm in (8, 16, 17, 18) else ()
            ) + (("blendMode", 10), ("weightMode", 0)),
            "cotan": (
                (("cageMode", fallback_cgm),) if cur_cgm in (8, 16, 17, 18) else ()
            ) + (("weightMode", 17),),
        }
        items = presets.get(preset, ())
        skipped = []
        cmds.undoInfo(openChunk=True)
        try:
            for attr, val in items:
                if not _set_if_free("{0}.{1}".format(node, attr), val):
                    skipped.append(attr)
        finally:
            cmds.undoInfo(closeChunk=True)
        if skipped:
            cmds.warning(self._tr("warn_preset_skipped").format(", ".join(skipped)))

    def initPlugin(self, deformerType):
        if not _ensure_plugin_loaded(deformerType):
            return None
        cage_tr_sel, target, state = self._resolve_create_selection()
        if state == "none":
            cmds.warning(self._tr("warn_sel_create"))
            return None
        cmds.undoInfo(openChunk=True)
        try:
            cmds.select(target, replace=True)
            deformer = cmds.deformer(type=deformerType)[0]
            cage_connected = False
            if cage_tr_sel:
                cage_shape = _get_mesh_shape(cage_tr_sel)
                if cage_shape:
                    cmds.connectAttr(cage_shape + ".worldMesh[0]", deformer + ".cageMesh", force=True)
                    _store_rest_cage(deformer, cage_shape)
                    cage_connected = True
            cmds.makePaintable(deformerType, "weights", attrType="multiFloat", shapeMode="deformer")
            if cage_connected and not cmds.about(batch=True):
                cage_tr = self._get_cage_transform(deformer)
                if cage_tr:
                    try:
                        xr_res = cmds.displaySurface(cage_tr, query=True, xRay=True)
                        is_xray = bool(xr_res[0]) if isinstance(xr_res, (list, tuple)) and xr_res else bool(xr_res)
                        c_sh = _get_mesh_shape(cage_tr) or cage_tr
                        is_wire = bool(cmds.getAttr(c_sh + ".overrideEnabled")) and not bool(cmds.getAttr(c_sh + ".overrideShading"))
                        if not is_xray and not is_wire:
                            cmds.displaySurface(cage_tr, xRay=True)
                    except Exception:
                        pass
                self.editCageVertices(deformer)
            _notify(self._tr("msg_created").format(deformerType, deformer))
            self.updateUI()
            return deformer
        finally:
            cmds.undoInfo(closeChunk=True)

    def _pick_cage_shape(self, node):
        own = set(cmds.ls(cmds.deformer(node, query=True, geometry=True) or [], long=True) or [])
        sel = cmds.ls(selection=True, long=True, objectsOnly=True) or []
        for item in reversed(sel):
            sh = _get_mesh_shape(item)
            sh = (cmds.ls(sh, long=True) or [sh])[0] if sh else None
            if sh and sh not in own:
                return sh
        return None

    def setCage(self, node):
        if not self._require_node(node):
            return
        shape = self._pick_cage_shape(node)
        if not shape:
            cmds.warning(self._tr("warn_sel_cage"))
            return
        cmds.undoInfo(openChunk=True)
        try:
            cmds.connectAttr(shape + ".worldMesh[0]", node + ".cageMesh", force=True)
            _store_rest_cage(node, shape)
            if cmds.objExists(node + ".rebindCage"):
                plug = node + ".rebindCage"
                cmds.setAttr(plug, int(cmds.getAttr(plug)) + 1)
            _notify(self._tr("msg_cage_set").format(shape, node))
            self.updateUI()
        finally:
            cmds.undoInfo(closeChunk=True)

    def rebindCage(self, node):
        if not self._require_node(node):
            return
        cmds.undoInfo(openChunk=True)
        try:
            stored = _store_rest_cage(node)
            if not stored and cmds.objExists(node + ".rebindCage"):
                plug = node + ".rebindCage"
                cmds.setAttr(plug, int(cmds.getAttr(plug)) + 1)
            cmds.dgdirty(node)
            _notify(self._tr("msg_rebound").format(node))
        finally:
            cmds.undoInfo(closeChunk=True)

    def resetCageToRest(self, node):
        if not self._require_node(node):
            return False
        cage_tr = self._get_cage_transform(node)
        if not cage_tr:
            cmds.warning(self._tr("warn_no_cage").format(node))
            return False
        cage_sh = _get_mesh_shape(cage_tr) or cage_tr
        if not cmds.objExists(node + ".restCagePoints"):
            cmds.warning(self._tr("warn_no_rest").format(node))
            return False
        rest_pts = cmds.getAttr(node + ".restCagePoints") or []
        n = int(cmds.polyEvaluate(cage_sh, vertex=True) or 0)
        if not rest_pts or len(rest_pts) != n:
            cmds.warning(self._tr("warn_no_rest").format(node))
            return False
        is_world = True
        if cmds.objExists(node + ".worldMode"):
            try:
                is_world = bool(cmds.getAttr(node + ".worldMode"))
            except Exception:
                is_world = True
        cmds.undoInfo(openChunk=True)
        try:
            for i in range(n):
                p = rest_pts[i]
                cmds.xform("{0}.vtx[{1}]".format(cage_sh, i), ws=is_world, os=not is_world, t=(p[0], p[1], p[2]))
            _notify(self._tr("msg_cage_reset").format(cage_tr.rsplit("|", 1)[-1]))
            return True
        finally:
            cmds.undoInfo(closeChunk=True)

    def deleteNode(self, node):
        if not cmds.objExists(node):
            self.updateUI()
            return
        cmds.undoInfo(openChunk=True)
        try:
            cmds.delete(node)
            self.updateUI()
        finally:
            cmds.undoInfo(closeChunk=True)

    def updateUI(self):
        if cmds.about(batch=True) or not self._childLayout:
            return
        if getattr(self, "_refresh_pending", False):
            return
        self._refresh_pending = True
        cmds.evalDeferred(self._refresh_now, lowestPriority=True)

    def _refresh_now(self):
        self._refresh_pending = False
        if cmds.about(batch=True) or not cmds.window(self.uiID, exists=True) or not self._childLayout:
            return
        if cmds.columnLayout(self._childLayout, exists=True):
            cmds.deleteUI(self._childLayout)
        self.createUISet()


def show():
    return UI_CageDeformer()
