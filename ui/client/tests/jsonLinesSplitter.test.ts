// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { JsonLinesSplitter } from '../src/api/JsonLinesSplitter';

describe('JsonLinesSplitter', () => {
  it('reads several whole lines from one push', () => {
    const splitter = new JsonLinesSplitter();

    expect(splitter.push('{"kind":"token","text":"a"}\n{"kind":"done"}\n')).toEqual([
      { kind: 'token', text: 'a' },
      { kind: 'done' },
    ]);
  });

  it('keeps a line cut across pushes until its end comes', () => {
    const splitter = new JsonLinesSplitter();

    expect(splitter.push('{"kind":"tok')).toEqual([]);
    expect(splitter.push('en","text":"a\\nb"}\n{"ki')).toEqual([{ kind: 'token', text: 'a\nb' }]);
    expect(splitter.push('nd":"done"}\n')).toEqual([{ kind: 'done' }]);
  });

  it('skips empty lines', () => {
    expect(new JsonLinesSplitter().push('\n\n{"kind":"done"}\n\n')).toEqual([{ kind: 'done' }]);
  });

  it('gives the last line on end, even with no line break after it', () => {
    const splitter = new JsonLinesSplitter();
    splitter.push('{"kind":"done"}');

    expect(splitter.end()).toEqual([{ kind: 'done' }]);
    expect(splitter.end()).toEqual([]);
  });
});
