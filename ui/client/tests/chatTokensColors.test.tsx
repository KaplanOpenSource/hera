import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup } from '@testing-library/react';
import { createTheme } from '@mui/material';
import { PIECES, DONE, ESTIMATE, mockChat, streams, ask, lineOf, hover } from './helpers/chatTokens';
import { keepEmotionCss } from './helpers/emotionCss';

// This file checks text colors, so it needs the CSS.
keepEmotionCss();

const { ChatPanel } = await import('../src/components/chat/ChatPanel');
const { REAL_LINE_TITLE } = await import('../src/components/chat/ChatTokens');
const { GUESS_HEADER, REAL_HEADER, PROMPT_ROW } = await import('../src/components/chat/ChatTokensTable');
const { useChatStore } = await import('../src/stores/useChatStore');

// The text color of each cell in the row that holds this text.
const rowColors = (text: string) => {
  const cells = screen.getByText(text).closest('tr')!.querySelectorAll('th, td');
  return Array.from(cells).map((cell) => {
    return getComputedStyle(cell).color;
  });
};

beforeEach(() => {
  vi.clearAllMocks();
  mockChat();
});

afterEach(() => {
  cleanup();
  useChatStore.setState({ chats: {} });
});

describe('ChatPanel token colors', () => {
  it('shows the four prompt parts lighter, in the header and the body', async () => {
    streams([PIECES, ESTIMATE, { kind: 'token', text: 'An' }, { kind: 'usage', prompt_tokens: 120, answer_tokens: 1 }, DONE]);
    render(<ChatPanel chatId="chat-1" />);
    await ask('agents');
    hover(lineOf(REAL_LINE_TITLE, '120', '1', '121'));
    const { secondary, disabled } = createTheme().palette.text;
    const expected = [secondary, secondary, disabled, disabled, disabled, disabled, secondary, secondary].map((color) => {
      return color.replace(/\s/g, '');
    });

    for (const text of [PROMPT_ROW, GUESS_HEADER, REAL_HEADER]) {
      const colors = rowColors(text).map((color) => {
        return color.replace(/\s/g, '');
      });
      expect(colors).toEqual(expected);
    }
  });
});
