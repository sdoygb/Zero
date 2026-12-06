#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Audit the rendered DOM of one Zhihu draft editor."""

import argparse
import json
import os
import time

from playwright.sync_api import sync_playwright


HERE = os.path.dirname(os.path.abspath(__file__))
STATE_FILE = os.path.join(HERE, 'storage_state.json')
UA = (
    'Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) '
    'AppleWebKit/537.36 (KHTML, like Gecko) '
    'Chrome/126.0.0.0 Safari/537.36'
)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('draft_id', help='Zhihu article/draft id')
    parser.add_argument('--headed', action='store_true')
    args = parser.parse_args()

    with sync_playwright() as p:
        browser = p.chromium.launch(headless=not args.headed)
        context = browser.new_context(
            storage_state=STATE_FILE,
            locale='zh-CN',
            user_agent=UA,
        )
        page = context.new_page()
        page.goto(
            f'https://zhuanlan.zhihu.com/p/{args.draft_id}/edit',
            wait_until='domcontentloaded',
            timeout=60000,
        )
        time.sleep(8)
        result = page.evaluate(
            r"""() => {
                const editor = document.querySelector('[contenteditable="true"]');
                const html = editor ? editor.innerHTML : '';
                const text = editor ? editor.innerText : '';
                const counts = (pattern) => (html.match(pattern) || []).length;
                const rawBr = (html.match(/&lt;br\s*\/?&gt;/gi) || []).length;
                return {
                    url: location.href,
                    title: document.title,
                    editor_found: Boolean(editor),
                    html_length: html.length,
                    text_length: text.length,
                    eeimg: counts(/eeimg=/g),
                    images: counts(/<img\b/gi),
                    blockquotes: counts(/<blockquote\b/gi),
                    nested_blockquotes: document.querySelectorAll('blockquote blockquote').length,
                    tables: counts(/<table\b/gi),
                    headings: counts(/<h[1-6]\b/gi),
                    raw_dollar_dollar: counts(/\$\$/g),
                    raw_inline_paren: counts(/\\\(|\\\)/g),
                    raw_block_bracket: counts(/\\\[|\\\]/g),
                    raw_backslash: counts(/\\/g),
                    visible_lt_br_gt: (text.match(/<br\s*\/?>/gi) || []).length,
                    visible_dollar_dollar: (text.match(/\$\$/g) || []).length,
                    starts_with_gt: text.split('\n').filter(line => /^\s*>/.test(line)).length,
                    literal_entities: rawBr,
                    br_samples: (() => {
                        const out = [];
                        const needle = '&lt;br';
                        let pos = 0;
                        while ((pos = html.indexOf(needle, pos)) >= 0 && out.length < 5) {
                            out.push(html.slice(Math.max(0, pos - 180), pos + 260));
                            pos += needle.length;
                        }
                        return out;
                    })(),
                    eeimg_samples: (() => {
                        const out = [];
                        let pos = 0;
                        while ((pos = html.indexOf('eeimg=', pos)) >= 0 && out.length < 5) {
                            out.push(html.slice(Math.max(0, pos - 180), pos + 420));
                            pos += 6;
                        }
                        return out;
                    })(),
                    sample: text.slice(0, 1500),
                };
            }"""
        )
        print(json.dumps(result, ensure_ascii=False, indent=2))
        browser.close()


if __name__ == '__main__':
    main()
