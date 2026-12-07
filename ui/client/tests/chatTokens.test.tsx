import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { ChatPanel } = await import('../src/components/chat/ChatPanel');
const {
  TOKENS_TITLE,
  GUESS_HEADER,
  REAL_HEADER,
  PROMPT_ROW,
  ANSWER_ROW,
  TOTAL_ROW,
  NO_TOKENS_TEXT,
  UNKNOWN_TOKENS_TEXT,
} = await import('../src/components/chat/ChatTokens');

let postJsonLines: ReturnType<typeof vi.fn>;

const CHUNK = {
  source: 'docs/toolkits/risk.md',
  section: 'Agents',
  chunk_type: 'doc',
  metadata: {},
  score: 0.8123,
  excerpt: 'An agent is a gas.',
};

const PIECES = { kind: 'pieces', chunks: [CHUNK] };
const DONE = { kind: 'done' };
const ESTIMATE = { kind: 'prompt_estimate', prompt_tokens: 130 };

// The next chat call sends these messages, then ends.
const streams = (messages: object[]) => {
  postJsonLines.mockImplementationOnce(async (_path: string, _body: object, onMessage: (message: object) => void) => {
    for (const message of messages) {
      onMessage(message);
    }
    return true;
  });
};

// The next chat call stays open; the test sends each message and ends it.
const openStream = () => {
  const stream = { send: (_message: object) => { }, end: () => { } };
  postJsonLines.mockImplementationOnce((_path: string, _body: object, onMessage: (message: object) => void) => {
    stream.send = onMessage;
    return new Promise((resolve) => {
      stream.end = () => resolve(true);
    });
  });
  return stream;
};

// Types the question and presses Enter, then lets the answer render.
const ask = async (question: string) => {
  const box = screen.getByPlaceholderText('Ask about Hera');
  fireEvent.change(box, { target: { value: question } });
  await act(async () => {
    fireEvent.keyDown(box, { key: 'Enter' });
  });
};

// The prompt, answer and total texts in the table row with this name.
const row = (name: string) => {
  const cells = screen.getByText(name).closest('tr')!.querySelectorAll('td');
  return [cells[0].textContent, cells[1].textContent, cells[2].textContent];
};

// The column names in the header row, after the title cell.
const headerRow = () => {
  const cells = screen.getByText(TOKENS_TITLE).closest('tr')!.querySelectorAll('th');
  return Array.from(cells).map((cell) => {
    return cell.textContent;
  });
};

const noTable = () => {
  return screen.queryByText(GUESS_HEADER) === null && screen.queryByText(TOKENS_TITLE) === null;
};

beforeEach(() => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
});

afterEach(() => {
  cleanup();
});

describe('ChatPanel token counts', () => {
  it('counts the word messages live while the answer streams', async () => {
    const stream = openStream();
    render(<ChatPanel />);
    await ask('agents');
    act(() => stream.send(PIECES));
    expect(noTable()).toBe(true);

    act(() => stream.send({ kind: 'token', text: 'An' }));
    expect(row(GUESS_HEADER)).toEqual([NO_TOKENS_TEXT, '1', NO_TOKENS_TEXT]);

    act(() => stream.send({ kind: 'token', text: ' agent' }));
    act(() => stream.send({ kind: 'token', text: ' is' }));
    expect(row(GUESS_HEADER)).toEqual([NO_TOKENS_TEXT, '3', NO_TOKENS_TEXT]);
    expect(row(REAL_HEADER)).toEqual([NO_TOKENS_TEXT, NO_TOKENS_TEXT, NO_TOKENS_TEXT]);

    await act(async () => {
      stream.send(DONE);
      stream.end();
    });
    expect(row(GUESS_HEADER)).toEqual([NO_TOKENS_TEXT, '3', NO_TOKENS_TEXT]);
  });

  it('shows the RAG prompt guess at once, before any word', async () => {
    const stream = openStream();
    render(<ChatPanel />);
    await ask('agents');
    act(() => stream.send(PIECES));
    act(() => stream.send(ESTIMATE));

    expect(headerRow()).toEqual([TOKENS_TITLE, PROMPT_ROW, ANSWER_ROW, TOTAL_ROW]);
    expect(row(GUESS_HEADER)).toEqual(['130', NO_TOKENS_TEXT, NO_TOKENS_TEXT]);
    expect(row(REAL_HEADER)).toEqual([NO_TOKENS_TEXT, NO_TOKENS_TEXT, NO_TOKENS_TEXT]);
    await act(async () => {
      stream.end();
    });
  });

  it('shows the guesses and the counts from Ollama, with both totals', async () => {
    streams([
      PIECES,
      ESTIMATE,
      { kind: 'token', text: 'An' },
      { kind: 'token', text: ' agent' },
      { kind: 'usage', prompt_tokens: 120, answer_tokens: 2 },
      DONE,
    ]);
    render(<ChatPanel />);

    await ask('agents');

    expect(row(GUESS_HEADER)).toEqual(['130', '2', '132']);
    expect(row(REAL_HEADER)).toEqual(['120', '2', '122']);
  });

  it('shows unknown for a missing prompt count, and no real total', async () => {
    streams([
      PIECES,
      { kind: 'token', text: 'Hi' },
      { kind: 'usage', prompt_tokens: null, answer_tokens: 1 },
      DONE,
    ]);
    render(<ChatPanel />);

    await ask('agents');

    expect(row(GUESS_HEADER)).toEqual([NO_TOKENS_TEXT, '1', NO_TOKENS_TEXT]);
    expect(row(REAL_HEADER)).toEqual([UNKNOWN_TOKENS_TEXT, '1', NO_TOKENS_TEXT]);
  });

  it('shows no table when the LLM sent no words', async () => {
    streams([PIECES, DONE]);
    render(<ChatPanel />);

    await ask('agents');

    expect(noTable()).toBe(true);
  });

  it('resets all numbers on a new question', async () => {
    streams([PIECES, ESTIMATE, { kind: 'token', text: 'Hi' }, { kind: 'usage', prompt_tokens: 120, answer_tokens: 1 }, DONE]);
    const stream = openStream();
    render(<ChatPanel />);
    await ask('agents');
    expect(row(GUESS_HEADER)).toEqual(['130', '1', '131']);
    expect(row(REAL_HEADER)).toEqual(['120', '1', '121']);

    await ask('agents again');
    act(() => stream.send(PIECES));

    expect(noTable()).toBe(true);
    await act(async () => {
      stream.end();
    });
  });
});
