#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""知乎批量建草稿（复现 Wechatsync 扩展的做法，只建草稿、绝不发布）。

原理（源码来自 wechatsync/Wechatsync 的 zhihu.ts 适配器）:
  POST  https://zhuanlan.zhihu.com/api/articles/drafts        {title:'',content:'',delta_time:0} -> {id}
  PATCH https://zhuanlan.zhihu.com/api/articles/{id}/draft    {title, content:<HTML>}
  capabilities 含 'draft'；draftOnly 默认为 true —— 扩展本身就不发布。

安全性:
  - 只创建私有草稿（无分发、无公开），风险远低于发布
  - 复用你真实的浏览器登录态（非无头 UI 点击）
  - 节流：篇间默认 25 秒；失败自动退避
  - 断点续传：drafts_created.json 记录，重跑跳过已完成

用法:
  python3 create_drafts.py --limit 3           # 先试 3 篇
  python3 create_drafts.py --run               # 全部（按需发清单）
  python3 create_drafts.py --run --interval 25 # 自定义间隔秒
"""
import argparse, datetime, glob, json, os, re, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
VJ_DIR = os.path.join(HERE, 'validate_out')
STATE_FILE = os.path.join(HERE, '.state', 'storage_state.json')
RECORD = os.path.join(HERE, 'drafts_created.json')
LOG = os.path.join(HERE, 'create_drafts.log')
UA = ('Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 '
      '(KHTML, like Gecko) Chrome/126.0.0.0 Safari/537.36')


def log(msg):
    line = time.strftime('%H:%M:%S ') + msg
    print(line, flush=True)
    with open(LOG, 'a', encoding='utf-8') as f:
        f.write(line + '\n')


def natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r'(\d+)', s)]


CREATE_JS = """async () => {
    const res = await fetch('https://zhuanlan.zhihu.com/api/articles/drafts', {
        method:'POST', credentials:'include',
        headers:{'Content-Type':'application/json','x-requested-with':'fetch'},
        body: JSON.stringify({title:'', content:'', delta_time:0})
    });
    if (!res.ok) return {ok:false, status:res.status, body:(await res.text()).slice(0,300)};
    const j = await res.json();
    return {ok:true, status:res.status, id: j.id};
}"""

PATCH_JS = """async ([id, t, h]) => {
    const res = await fetch('https://zhuanlan.zhihu.com/api/articles/'+id+'/draft', {
        method:'PATCH', credentials:'include',
        headers:{'Content-Type':'application/json','x-requested-with':'fetch'},
        body: JSON.stringify({title:t, content:h})
    });
    const txt = await res.text();
    return {status:res.status, len:txt.length};
}"""

READ_JS = """async (id) => {
    const res = await fetch('https://zhuanlan.zhihu.com/api/articles/'+id+'/draft',
        {credentials:'include', headers:{'x-requested-with':'fetch'}});
    if(!res.ok) return {status:res.status};
    const j = await res.json();
    return {status:res.status, title:j.title, content_len:(j.content||'').length,
            eeimg:((j.content||'').match(/eeimg=/g)||[]).length};
}"""


def main():
    global LOG
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', action='store_true')
    ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--interval', type=int, default=25, help='篇间间隔秒')
    ap.add_argument('--headed', action='store_true')
    ap.add_argument('--match', default='', help='只处理文件名包含该文本的文章')
    ap.add_argument('--update', action='store_true', help='更新已有草稿而不是新建')
    ap.add_argument('--dir', default=VJ_DIR, help='载荷 JSON 目录（默认 validate_out）')
    ap.add_argument('--record', default=RECORD, help='断点续传记录文件（默认 drafts_created.json）')
    ap.add_argument('--log', default=LOG, help='日志文件（默认 create_drafts.log）')
    ap.add_argument('--channel', default=None,
                    help='浏览器通道，如 chrome；默认用 playwright 自带 chromium')
    args = ap.parse_args()

    vj_dir, record_path = args.dir, args.record
    LOG = args.log

    from playwright.sync_api import sync_playwright

    # 下划线开头的文件（如 _manifest.json）是元数据，不是载荷
    files = sorted([os.path.basename(f)
                    for f in glob.glob(os.path.join(vj_dir, '*.json'))
                    if not os.path.basename(f).startswith('_')],
                   key=natural_key)
    if args.match:
        files = [f for f in files if args.match in f]
    record = json.load(open(record_path, encoding='utf-8')) if os.path.exists(record_path) else {}
    if args.update:
        todo = [f for f in files if record.get(f, {}).get('ok')]
        log(f'待更新草稿 {len(todo)} 篇')
    else:
        todo = [f for f in files if not record.get(f, {}).get('ok')]
        log(f'待建草稿 {len(todo)} 篇（已完成 {len(files)-len(todo)}）')
    if args.limit:
        todo = todo[:args.limit]
    if not args.run:
        log('预览模式：加 --run 开始。前 10 篇：')
        for f in todo[:10]:
            log('  ' + f)
        return

    ok = fail = 0
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=not args.headed, channel=args.channel)
        ctx = browser.new_context(storage_state=STATE_FILE, locale='zh-CN', user_agent=UA)
        page = ctx.new_page()
        page.goto('https://www.zhihu.com/', wait_until='domcontentloaded', timeout=60000)
        time.sleep(5)
        # 登录检查
        me = page.evaluate("""async () => {
            const r = await fetch('https://www.zhihu.com/api/v4/me', {credentials:'include'});
            return r.ok ? (await r.json()).name : null;
        }""")
        if not me:
            log('✗ 登录态无效，停止')
            browser.close()
            return
        log(f'登录用户: {me}')

        for i, name in enumerate(todo, 1):
            payload = json.load(open(os.path.join(vj_dir, name), encoding='utf-8'))
            title, html = payload['title'], payload['body']
            try:
                if args.update:
                    did = record[name].get('draft_id')
                    if not did:
                        raise RuntimeError('更新模式下缺少已有 draft_id')
                else:
                    r1 = page.evaluate(CREATE_JS)
                    if not r1.get('ok'):
                        raise RuntimeError(f"建草稿失败 {r1}")
                    did = r1['id']
                    time.sleep(2)
                r2 = page.evaluate(PATCH_JS, [did, title, html])
                if r2.get('status') not in (200, 204):
                    raise RuntimeError(f"写内容失败 {r2}")
                time.sleep(1.5)
                r3 = page.evaluate(READ_JS, did)
                good = r3.get('title') == title and (r3.get('content_len') or 0) > 500
                if not good:
                    raise RuntimeError(f"读回校验失败 {r3}")
                url = f'https://zhuanlan.zhihu.com/p/{did}/edit'
                log(f'[{i}/{len(todo)}] ✓ {title[:34]} | {r3["content_len"]}字符 {r3["eeimg"]}公式 | {did}')
                record[name] = {'ok': True, 'draft_id': did, 'url': url,
                                'title': title, 'eeimg': r3['eeimg'],
                                'birth': payload.get('_birth'),
                                'src': payload.get('_src'),
                                'time': datetime.datetime.now().isoformat()}
                ok += 1
            except Exception as e:
                log(f'[{i}/{len(todo)}] ✗ {name}: {str(e)[:160]}')
                record[name] = {'ok': False, 'err': str(e)[:200],
                                'time': datetime.datetime.now().isoformat()}
                fail += 1
                time.sleep(20)   # 失败后退避
            json.dump(record, open(record_path, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
            if i < len(todo):
                time.sleep(args.interval)
        browser.close()
    log(f'== 完成: 成功 {ok} 失败 {fail} ==')


if __name__ == '__main__':
    main()
