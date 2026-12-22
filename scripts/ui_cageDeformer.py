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
            "1. Select the cage mesh first.\n"
            "2. Shift-select the target mesh to deform.\n"
            "3. Click a Create button below."
        ),
        "create_basic": "Create cageDeformer",
        "create_arap": "Create cageDeformerARAP",
        "create_mvc": "Create cageDeformerMVC",
        "paint": "Paint Weights",
        "refresh": "Refresh",
        "lang_btn": "日本語",
        "select": "Select",
        "rebind": "Rebind Cage",
        "set_cage": "Set Selected as Cage",
        "delete": "Delete",
        "sec_basic": "Basic",
        "sec_weights": "Weights",
        "sec_arap": "ARAP Regularization",
        "presets": "Presets:",
        "p_lie": "Lie (SRL)",
        "p_rigid": "Rigid Smooth",
        "p_linear": "Fast Linear",
        "p_cotan": "Cotan Harmonic",
        "empty": "No cage deformer nodes in the current scene.",
        "warn_sel_create": "Select a cage mesh first, then Shift-select a target mesh (or select a target mesh alone).",
        "warn_sel_cage": "Select a polygon cage mesh transform or shape.",
        "warn_missing": "Plugin '{0}' could not be loaded for Maya {1}. Build it with 'python build.py' or check MAYA_PLUG_IN_PATH.",
        "warn_missing_mvc": "Plugin 'cageDeformerMVC' is not installed. Drag and drop CageMVC's install.mel into the Maya viewport or check MAYA_PLUG_IN_PATH.",
        "msg_created": "Created {0}: {1}",
        "msg_rebound": "Rebound rest cage for {0}",
        "msg_cage_set": "Connected {0} as cage for {1}",
        "menu_create": "CageDeformer",
        "menu_samples": "Samples",
        "confirm_sample": "Open sample scene '{0}'?\nUnsaved changes in the current scene will be lost.",
        "warn_no_sample": "Sample scene not found: {0}",
    },
    "ja": {
        "title": "Cage Deformer",
        "how_title": "使い方",
        "how_body": (
            "1. 最初にケージメッシュを選択します。\n"
            "2. Shift キーを押しながら変形対象のメッシュを選択します。\n"
            "3. 下の「作成」ボタンをクリックします。"
        ),
        "create_basic": "cageDeformer を作成",
        "create_arap": "cageDeformerARAP を作成",
        "create_mvc": "cageDeformerMVC を作成",
        "paint": "ウェイトペイント",
        "refresh": "更新",
        "lang_btn": "EN",
        "select": "選択",
        "rebind": "ケージ再バインド",
        "set_cage": "選択をケージに設定",
        "delete": "削除",
        "sec_basic": "基本設定",
        "sec_weights": "ウェイト設定",
        "sec_arap": "ARAP メッシュ正則化",
        "presets": "プリセット:",
        "p_lie": "Lie (SRL)",
        "p_rigid": "剛体スムース",
        "p_linear": "高速線形",
        "p_cotan": "Cotan 調和",
        "empty": "シーン内に CageDeformer ノードがありません。",
        "warn_sel_create": "ケージメッシュ → 対象メッシュの順に選択してください（対象メッシュ単体でも作成できます）。",
        "warn_sel_cage": "ケージにするポリゴンメッシュを選択してください。",
        "warn_missing": "プラグイン '{0}' を Maya {1} で読み込めませんでした。'python build.py' でビルドするか MAYA_PLUG_IN_PATH を確認してください。",
        "warn_missing_mvc": "'cageDeformerMVC' プラグインが見つかりません。CageMVC の install.mel をビューポートにドロップするか MAYA_PLUG_IN_PATH を確認してください。",
        "msg_created": "{0} を作成しました: {1}",
        "msg_rebound": "{0} のケージ初期形状を再バインドしました",
        "msg_cage_set": "{0} を {1} のケージに接続しました",
        "menu_create": "CageDeformer",
        "menu_samples": "サンプル",
        "confirm_sample": "サンプルシーン '{0}' を開きますか？\n現在のシーンの未保存の変更は失われます。",
        "warn_no_sample": "サンプルシーンが見つかりません: {0}",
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
    if not node or not cmds.objExists(node):
        return None
    if cmds.nodeType(node) == "mesh":
        return node
    shapes = cmds.listRelatives(node, shapes=True, noIntermediate=True, type="mesh", fullPath=True) or []
    if shapes:
        return shapes[0]
    shapes = cmds.listRelatives(node, shapes=True, type="mesh", fullPath=True) or []
    return shapes[0] if shapes else None


def _get_selected_transforms():
    return cmds.ls(selection=True, type="transform", long=False) or []


def _notify(msg):
    try:
        if not cmds.about(batch=True):
            cmds.inViewMessage(amg=msg, pos="topCenter", fade=True, fadeStayTime=1800)
    except Exception:
        pass
    print(msg)


def _safe_attr_ctrl(node, attr, label):
    plug = "{0}.{1}".format(node, attr)
    if cmds.objExists(plug):
        cmds.attrControlGrp(label=label, attribute=plug)


def _safe_slider(node, attr, label, mn, mx):
    plug = "{0}.{1}".format(node, attr)
    if cmds.objExists(plug):
        cmds.attrFieldSliderGrp(
            label=label,
            attribute=plug,
            minValue=mn,
            maxValue=mx,
            columnWidth3=(155, 65, 160),
        )


class UI_CageDeformer(object):
    uiID = "CageDeformer"
    title = "CageDeformerPlugin"

    def __init__(self):
        self.lang = _get_lang()
        self._childLayout = None
        for dtype in DEFORMER_TYPES:
            _ensure_plugin_loaded(dtype, quiet=True)
        if not cmds.about(batch=True):
            self._build_window()

    def _tr(self, key):
        return _TEXT[self.lang][key]

    def _build_window(self):
        if cmds.window(self.uiID, exists=True):
            cmds.deleteUI(self.uiID)
        win = cmds.window(
            self.uiID,
            title=self._tr("title"),
            menuBar=True,
            widthHeight=(470, 560),
            sizeable=True,
        )
        cmds.menu(label=self._tr("menu_create"), tearOff=True)
        for dtype in DEFORMER_TYPES:
            cmds.menuItem(label=dtype, command=lambda _x, dt=dtype: self.initPlugin(dt))
        cmds.menuItem(divider=True)
        cmds.menuItem(label="cageDeformerMVC", command=lambda _x: self.initPlugin("cageDeformerMVC"))
        self._build_samples_menu()

        self._root = cmds.formLayout(numberOfDivisions=100)
        self._header = cmds.columnLayout(adjustableColumn=True, rowSpacing=4)
        with_parent = self._header
        cmds.setParent(with_parent)
        cmds.rowLayout(numberOfColumns=3, adjustableColumn=1, columnAttach=[(1, "both", 2), (2, "both", 2), (3, "both", 2)])
        cmds.text(label="<b>Cage Deformer</b>  (Maya 2014–2027)", align="left")
        cmds.button(label=self._tr("refresh"), width=72, command=lambda _x: self.updateUI())
        cmds.button(label=self._tr("lang_btn"), width=72, command=lambda _x: self._toggle_lang())
        cmds.setParent(with_parent)

        cmds.frameLayout(label=self._tr("how_title"), collapsable=True, collapse=True, marginWidth=6, marginHeight=4)
        cmds.text(label=self._tr("how_body"), align="left")
        cmds.setParent(with_parent)

        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(220, 220))
        cmds.button(
            label=self._tr("create_basic"),
            height=28,
            backgroundColor=(0.24, 0.42, 0.56),
            command=lambda _x: self.initPlugin("cageDeformer"),
        )
        cmds.button(
            label=self._tr("create_arap"),
            height=28,
            backgroundColor=(0.28, 0.48, 0.40),
            command=lambda _x: self.initPlugin("cageDeformerARAP"),
        )
        cmds.setParent(with_parent)

        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(220, 220))
        cmds.button(label=self._tr("create_mvc"), command=lambda _x: self.initPlugin("cageDeformerMVC"))
        cmds.button(label=self._tr("paint"), command=lambda _x: self._paint_weights())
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
        cmds.showWindow(win)

    def _toggle_lang(self):
        self.lang = "ja" if self.lang == "en" else "en"
        cmds.optionVar(stringValue=(OPT_LANG, self.lang))
        self._build_window()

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
        sel = cmds.ls(selection=True, long=True) or []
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
            if target_node and cmds.objExists(target_node) and cmds.nodeType(target_node) in deformer_types:
                candidates.append((cmds.nodeType(target_node), target_node))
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

    def _build_node_card(self, node, dtype):
        cmds.setParent(self._childLayout)
        card = cmds.frameLayout(
            label="{0}  [{1}]".format(node, dtype),
            collapsable=True,
            collapse=False,
            marginWidth=6,
            marginHeight=6,
        )
        cmds.columnLayout(adjustableColumn=True, rowSpacing=4)

        # Header buttons
        cmds.rowLayout(numberOfColumns=4, columnWidth4=(64, 128, 150, 70))
        cmds.button(label=self._tr("select"), command=lambda _x, n=node: cmds.select(n, replace=True))
        cmds.button(label=self._tr("rebind"), command=lambda _x, n=node: self.rebindCage(n))
        cmds.button(label=self._tr("set_cage"), command=lambda _x, n=node: self.setCage(n))
        cmds.button(label=self._tr("delete"), backgroundColor=(0.52, 0.24, 0.24), command=lambda _x, n=node: self.deleteNode(n))
        cmds.setParent("..")

        if dtype == "cageDeformerMVC":
            _safe_attr_ctrl(node, "envelope", "Envelope")
            _safe_attr_ctrl(node, "worldMode", "World Mode")
            _safe_attr_ctrl(node, "blendMode", "Blend Mode")
            cmds.setParent(card)
            cmds.setParent(self._childLayout)
            return

        # Presets
        cmds.rowLayout(numberOfColumns=5, columnWidth5=(74, 82, 92, 82, 92))
        cmds.text(label=self._tr("presets"), align="left")
        cmds.button(label=self._tr("p_lie"), command=lambda _x, n=node: self._apply_preset(n, "lie"))
        cmds.button(label=self._tr("p_rigid"), command=lambda _x, n=node: self._apply_preset(n, "rigid"))
        cmds.button(label=self._tr("p_linear"), command=lambda _x, n=node: self._apply_preset(n, "linear"))
        cmds.button(label=self._tr("p_cotan"), command=lambda _x, n=node: self._apply_preset(n, "cotan"))
        cmds.setParent("..")

        # Basic section
        cmds.frameLayout(label=self._tr("sec_basic"), collapsable=True, collapse=False, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "envelope", "Envelope")
        _safe_attr_ctrl(node, "cageMode", "Cage Mode")
        _safe_attr_ctrl(node, "blendMode", "Blend Mode")
        _safe_attr_ctrl(node, "rotationConsistency", "Rotation Consistency")
        _safe_attr_ctrl(node, "frechetSum", "Frechet Sum")
        _safe_attr_ctrl(node, "symmetricFace", "Symmetrise Face")
        _safe_attr_ctrl(node, "normaliseTet", "Normalise Cage Tet")
        cmds.setParent("..")
        cmds.setParent("..")

        # Weights section
        cmds.frameLayout(label=self._tr("sec_weights"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "weightMode", "Weight Mode")
        _safe_slider(node, "effectRadius", "Effect Radius", 0.001, 20.0)
        _safe_slider(node, "normExponent", "Norm Exponent", 0.1, 8.0)
        _safe_attr_ctrl(node, "normaliseWeight", "Normalise Weight")
        _safe_attr_ctrl(node, "areaWeighted", "Area Weight")
        _safe_attr_ctrl(node, "positiveWeight", "Positive Weight")
        _safe_attr_ctrl(node, "neighbourWeighting", "Neighbour Weighting")
        cmds.setParent("..")
        cmds.setParent("..")

        # ARAP section
        if dtype == "cageDeformerARAP":
            cmds.frameLayout(label=self._tr("sec_arap"), collapsable=True, collapse=False, marginWidth=4, marginHeight=4)
            cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
            _safe_slider(node, "iteration", "Iteration", 1, 20)
            _safe_attr_ctrl(node, "tetMode", "Tet Mode")
            _safe_attr_ctrl(node, "constraintMode", "Constraint Mode")
            _safe_slider(node, "constraintWeight", "Constraint Weight", 1e-10, 100.0)
            _safe_slider(node, "constraintRadius", "Constraint Radius", 0.001, 10.0)
            _safe_slider(node, "translationWeight", "Translation Weight", 0.0, 1.0)
            cmds.setParent("..")
            cmds.setParent("..")

        cmds.setParent(self._childLayout)

    def _apply_preset(self, node, preset):
        cmds.undoInfo(openChunk=True)
        try:
            if preset == "lie":
                cmds.setAttr(node + ".cageMode", 2)      # vertex
                cmds.setAttr(node + ".blendMode", 0)     # expSO+expSym
                cmds.setAttr(node + ".weightMode", 0)    # inverse
            elif preset == "rigid":
                cmds.setAttr(node + ".cageMode", 18)     # MLS-RIGID
                cmds.setAttr(node + ".blendMode", 0)
                cmds.setAttr(node + ".weightMode", 0)
            elif preset == "linear":
                cmds.setAttr(node + ".blendMode", 10)    # linear
                cmds.setAttr(node + ".weightMode", 0)
            elif preset == "cotan":
                cmds.setAttr(node + ".weightMode", 17)   # harmonic-cotan
        except Exception as exc:
            cmds.warning(str(exc))
        finally:
            cmds.undoInfo(closeChunk=True)

    def initPlugin(self, deformerType):
        if not _ensure_plugin_loaded(deformerType):
            return None
        meshes = _get_selected_transforms()
        if not meshes:
            cmds.warning(self._tr("warn_sel_create"))
            return None
        cmds.undoInfo(openChunk=True)
        try:
            target = meshes[-1]
            cmds.select(target, replace=True)
            deformer = cmds.deformer(type=deformerType)[0]
            if len(meshes) > 1:
                cage_shape = _get_mesh_shape(meshes[-2])
                if cage_shape:
                    cmds.connectAttr(cage_shape + ".worldMesh[0]", deformer + ".cageMesh", force=True)
            cmds.makePaintable(deformerType, "weights", attrType="multiFloat", shapeMode="deformer")
            _notify(self._tr("msg_created").format(deformerType, deformer))
            self.updateUI()
            return deformer
        finally:
            cmds.undoInfo(closeChunk=True)

    def setCage(self, node):
        sel = cmds.ls(selection=True) or []
        if not sel:
            cmds.warning(self._tr("warn_sel_cage"))
            return
        shape = _get_mesh_shape(sel[-1])
        if not shape:
            cmds.warning(self._tr("warn_sel_cage"))
            return
        cmds.undoInfo(openChunk=True)
        try:
            cmds.connectAttr(shape + ".worldMesh[0]", node + ".cageMesh", force=True)
            if cmds.objExists(node + ".rebindCage"):
                plug = node + ".rebindCage"
                cmds.setAttr(plug, int(cmds.getAttr(plug)) + 1)
            _notify(self._tr("msg_cage_set").format(shape, node))
            self.updateUI()
        finally:
            cmds.undoInfo(closeChunk=True)

    def rebindCage(self, node):
        cmds.undoInfo(openChunk=True)
        try:
            if cmds.objExists(node + ".rebindCage"):
                plug = node + ".rebindCage"
                cmds.setAttr(plug, int(cmds.getAttr(plug)) + 1)
                cmds.dgdirty(node)
                _notify(self._tr("msg_rebound").format(node))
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
        if cmds.columnLayout(self._childLayout, exists=True):
            cmds.deleteUI(self._childLayout)
        self.createUISet()


def show():
    return UI_CageDeformer()
