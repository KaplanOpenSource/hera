import { act, fireEvent, screen } from '@testing-library/react';
import { vi } from 'vitest';
import { mockApiCall } from './mockApiCall';

const CHUNK = {
  source: 'docs/toolkits/risk.md',
  section: 'Agents',
  chunk_type: 'doc',
  metadata: {},
  score: 0.8123,
  excerpt: 'An agent is a gas.',
};

export const PIECES = { kind: 'pieces', chunks: [CHUNK] };
export const DONE = { kind: 'done' };
export const ESTIMATE = { kind: 'prompt_estimate', prompt_tokens: 130, pieces_tokens: 100, project_tokens: null };
// The guess prompt in the short line: prompt (question + instructions + pieces).
export const GUESS_PROMPT = '130 (30 + 100)';

export let postJsonLines: ReturnType<typeof vi.fn>;

export const mockChat = () => {
  ({ postJsonLines } = mockApiCall());
};

// The next chat call sends these messages, then ends.
export const streams = (messages: object[]) => {
  postJsonLines.mockImplementationOnce(async (_path: string, _body: object, onMessage: (message: object) => void) => {
    for (const message of messages) {
      onMessage(message);
    }
    return true;
  });
};

// Types the question and presses Enter, then lets the answer render.
export const ask = async (question: string) => {
  const box = screen.getByPlaceholderText('Ask about Hera');
  fireEvent.change(box, { target: { value: question } });
  await act(async () => {
    fireEvent.keyDown(box, { key: 'Enter' });
  });
};

// The short token line, as the user sees it.
export const lineOf = (title: string, prompt: string, answer: string, total: string) => {
  return `${title}: ${prompt} + ${answer} = ${total}`;
};

// The outlined box that holds the short line or the table.
const boxOf = (text: string) => {
  return screen.getByText(text).closest('.MuiPaper-root')!;
};

// Hovers over the box of this short line; the table takes its place.
export const hover = (line: string) => {
  const box = boxOf(line);
  fireEvent.mouseEnter(box);
  return box;
};
