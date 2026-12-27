// @vitest-environment node
import { describe, it, expect } from 'vitest';
import { makeChatId } from '../src/components/chat/makeChatId';

describe('makeChatId', () => {
  it('is chat- + the local time with milliseconds + 4 random upper case letters or digits', () => {
    const id = makeChatId(new Date(2026, 11, 7, 10, 15, 0, 123));

    expect(id).toMatch(/^chat-2026-12-07T10-15-00-123-[A-Z0-9]{4}$/);
  });

  it('pads short numbers with zeros', () => {
    const id = makeChatId(new Date(2026, 0, 2, 3, 4, 5, 6));

    expect(id).toMatch(/^chat-2026-01-02T03-04-05-006-[A-Z0-9]{4}$/);
  });

  it('gives two chats made at the same time different ids', () => {
    const now = new Date();
    const ids = new Set<string>();
    for (let count = 0; count < 20; count++) {
      ids.add(makeChatId(now));
    }

    expect(ids.size).toBeGreaterThan(1);
  });
});
