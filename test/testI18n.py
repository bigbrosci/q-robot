"""Interface language: catalogs, lookup rules, settings value and the real main window in several languages."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
PLACEHOLDER = re.compile(r'%(?:\.\d+)?[sdgfr]|%%')


def check_catalog():
    from p4vasp import i18n
    folder = ROOT/'data'/'i18n'
    base = json.loads((folder/'zh_CN.json').read_text(encoding='utf-8'))['strings']
    assert len(base) > 1000, len(base)
    for english, chinese in base.items():
        assert english and chinese and english != chinese, english
    codes = [code for code, name in i18n.LANGUAGES]
    assert codes[:3] == ['en', 'zh_CN', 'zh_TW'] and len(codes) == 11, codes
    assert sorted(path.stem for path in folder.glob('*.json')) == sorted(codes[1:])
    for code, name in i18n.LANGUAGES[1:]:
        data = json.loads((folder/(code+'.json')).read_text(encoding='utf-8'))
        assert data['language'] == code and data['name'] == name, code
        strings = data['strings']
        # Every catalog covers the same English entries as zh_CN.
        assert set(strings) <= set(base) and len(strings) > 0.9*len(base), (code, len(strings))
        for english, shown in strings.items():
            assert shown, (code, english)
            # The filled-in values go back in the same order.
            assert PLACEHOLDER.findall(english) == PLACEHOLDER.findall(shown), (code, english)


def check_lookup():
    from p4vasp import i18n
    os.environ['P4VASP_LANGUAGE'] = 'en'; i18n.reset()
    assert not i18n.active() and i18n.tr('Save') == 'Save' and i18n.source('Save') == 'Save'
    os.environ['P4VASP_LANGUAGE'] = 'zh'; i18n.reset()
    assert i18n.language() == 'zh_CN' and i18n.active()
    tr = i18n.tr
    assert tr('Save') == '保存' and tr('  Save ') == '  保存 '
    assert tr('保存') == '保存'                                  # already translated
    assert i18n.source('保存') == 'Save'
    assert tr('Processing DOS step 3/20') == '正在处理 DOS 步 3/20'  # %d template
    assert tr('Cannot load settings: boom') == '无法加载设置：boom'
    assert tr('Export failed: disk full') == '导出失败：disk full'  # ': ' prefix
    assert tr('Open Energy convergence') == '打开 能量收敛'            # value is an entry too
    assert tr('Open my_file.txt') == '打开 my_file.txt'                # file names stay
    assert tr('Untranslated words stay') == 'Untranslated words stay'
    assert i18n.tr_markup('<b>Analysis</b>') == '<b>分析</b>'
    assert i18n.tr_markup('<i>Save</i> it') == '<i>保存</i> it'
    for value, code, saved, processing in (('zh_TW', 'zh_TW', '儲存', '正在處理 DOS 步 3/20'),
                                           ('zh-HK', 'zh_TW', '儲存', None),
                                           ('ja_JP.UTF-8', 'ja', '保存', 'DOS を処理中 ステップ 3/20'),
                                           ('ar', 'ar', 'حفظ', 'معالجة DOS، الخطوة 3/20'),
                                           ('de', 'de', 'Speichern', 'DOS-Verarbeitung, Schritt 3/20'),
                                           ('xx', 'en', 'Save', None)):
        os.environ['P4VASP_LANGUAGE'] = value; i18n.reset()
        assert i18n.language() == code, (value, i18n.language())
        assert tr('Save') == saved, (value, tr('Save'))
        if processing:
            assert tr('Processing DOS step 3/20') == processing, (value, tr('Processing DOS step 3/20'))
    os.environ['P4VASP_LANGUAGE'] = 'zh'; i18n.reset()


def check_settings_value():
    from p4vasp.resource_data import validate
    base = dict(version=1, sphere_size=2.0)
    for code in ('en', 'zh_CN', 'zh_TW', 'fr', 'ar'):
        validate('general', json.dumps(dict(base, language=code)))
    try:
        validate('general', json.dumps(dict(base, language='xx')))
    except ValueError as error:
        assert 'Language must be one of' in str(error)
    else:
        raise AssertionError('xx accepted')


GUI = r'''
import os, sys, time, traceback
from pathlib import Path
ROOT = Path(sys.argv[1]); os.chdir(sys.argv[2]); sys.argv = ['p4v.py']
sys.excepthook = lambda *a: (traceback.print_exception(*a), os._exit(3))
from p4vasp import scheduler
from p4vasp.gtk3 import Gtk
from p4vasp.applet import getAppletFrame
assert Gtk.init_check()[0]
ns = {'__name__': 'i18n_regression'}
exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0], str(ROOT/'p4v.py'), 'exec'), ns)
ns['schedule'](ns['init']())
def pump(seconds=.4):
    end = time.monotonic()+seconds
    while time.monotonic() < end:
        next(scheduler())
        for _ in range(30):
            if not Gtk.events_pending(): break
            Gtk.main_iteration_do(False)
        time.sleep(.005)
pump(1.5)
frame = getAppletFrame()
# Code finds menu items by their English widget name in every language;
# getMenuItem would add a duplicate item if the lookup failed.
names = [frame.getMenuItem(path).get_label() for path in (['Analysis'], ['Settings', 'General'], ['About'])]
labels = [item.get_label() for item in frame.menubar.get_children()]
from p4vasp.gtk3.general_settings import GeneralSettings
from p4vasp.resource_data import ResourceStore
page = GeneralSettings(ResourceStore(), None)
combo = [row[0] for row in page.language.get_model()]
rtl = Gtk.Widget.get_default_direction() == Gtk.TextDirection.RTL
print('RESULT', repr((labels, names, combo, page.language.get_active_id(), rtl)))
os._exit(0)
'''


def check_window(code):
    env = dict(os.environ, P4VASP_LANGUAGE=code, PYTHONPATH=str(ROOT/'lib'))
    with tempfile.TemporaryDirectory() as home:
        env['HOME'] = home
        run = subprocess.run([sys.executable, '-c', GUI, str(ROOT), home], env=env,
                             capture_output=True, text=True, timeout=240)
    line = [l for l in run.stdout.splitlines() if l.startswith('RESULT ')]
    assert run.returncode == 0 and line, run.stdout[-2000:]+run.stderr[-3000:]
    labels, names, combo, active, rtl = eval(line[0][7:])
    assert combo == ['English', '简体中文', '繁體中文', 'Español', 'हिन्दी', 'العربية', 'Français',
                     'Português', 'Русский', '日本語', 'Deutsch'] and active == 'en', (combo, active)
    assert rtl == (code == 'ar'), (code, rtl)
    return labels, names


def main():
    check_catalog()
    check_lookup()
    check_settings_value()
    if os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY') or os.environ.get('GDK_BACKEND') == 'broadway':
        (zh, zh_names), (en, en_names) = check_window('zh_CN'), check_window('en')
        assert en_names == ['Analysis', 'General', 'About'], en_names
        assert zh_names == ['分析', '常规', '关于'], zh_names
        assert 'Settings' in en and 'File' in en and '设置' in zh and '文件' in zh, (zh, en)
        # Same items in the same order; the Chinese community items (QQ群 ...) are already Chinese.
        assert len(zh) == len(en) and zh[:7] == ['文件', '编辑', '结构', '数据库', '分析', '设置', '关于'], (zh, en)
        tw, tw_names = check_window('zh_TW')
        assert tw_names == ['分析', '一般', '關於'] and tw[:7] == ['檔案', '編輯', '結構', '資料庫', '分析', '設定', '關於'], (tw, tw_names)
        ar, ar_names = check_window('ar')
        assert ar_names[0] == 'التحليل' and ar[0] == 'ملف', (ar, ar_names)
    else:
        print('no display: main-window check skipped')
    print('i18n OK')


if __name__ == '__main__':
    main()
