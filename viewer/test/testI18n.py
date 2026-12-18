"""Interface language: catalogs, lookup rules and the settings value (the V2 window is checked by testV2Language)."""
import json
import os
from pathlib import Path
import re
import sys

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


def main():
    check_catalog()
    check_lookup()
    check_settings_value()
    print('i18n OK')


if __name__ == '__main__':
    main()
