import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup, act } from '@testing-library/react';
import { createTheme } from '@mui/material';
import { mockApiCall } from './helpers/mockApiCall';

const { ChatPanel } = await import('../src/components/chat/ChatPanel');
const { GUESS_LINE_TITLE, REAL_LINE_TITLE } = await import('../src/components/chat/ChatTokens');
const {
  TOKENS_TITLE,
  GUESS_HEADER,
  REAL_HEADER,
  PROMPT_ROW,
  QUESTION_COLUMN,
  PIECES_COLUMN,
  PROJECT_COLUMN,
  HISTORY_COLUMN,
  ANSWER_ROW,
  TOTAL_ROW,
  NO_TOKENS_TEXT,
  UNKNOWN_TOKENS_TEXT,
} = await import('../src/components/chat/ChatTokensTable');
const { useChatStore } = await import('../src/stores/useChatStore');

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
const ESTIMATE = { kind: 'prompt_estimate', prompt_tokens: 130, pieces_tokens: 100, project_tokens: null };
// The guess prompt in the short line: prompt (question + instructions + pieces).
const GUESS_PROMPT = '130 (30 + 100)';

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

// The prompt, answer and total texts in the table row with this name; the prompt parts are checked apart.
const row = (name: string) => {
  const cells = screen.getByText(name).closest('tr')!.querySelectorAll('td');
  return [cells[0].textContent, cells[5].textContent, cells[6].textContent];
};

// The column names in the header row, after the title cell.
const headerRow = () => {
  const cells = screen.getByText(TOKENS_TITLE).closest('tr')!.querySelectorAll('th');
  return Array.from(cells).map((cell) => {
    return cell.textContent;
  });
};

// The text color of each cell in the row that holds this text.
const rowColors = (text: string) => {
  const cells = screen.getByText(text).closest('tr')!.querySelectorAll('th, td');
  return Array.from(cells).map((cell) => {
    return getComputedStyle(cell).color;
  });
};

// The short token line, as the user sees it.
const lineOf = (title: string, prompt: string, answer: string, total: string) => {
  return `${title}: ${prompt} + ${answer} = ${total}`;
};

// The outlined box that holds the short line or the table.
const boxOf = (text: string) => {
  return screen.getByText(text).closest('.MuiPaper-root')!;
};

// Hovers over the box of this short line; the table takes its place.
const hover = (line: string) => {
  const box = boxOf(line);
  fireEvent.mouseEnter(box);
  return box;
};

const noTokens = () => {
  return screen.queryByText(/^Token usage/) === null && screen.queryByText(GUESS_HEADER) === null;
};

beforeEach(() => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
});

afterEach(() => {
  cleanup();
  useChatStore.setState({ chats: {} });
});

describe('ChatPanel token counts', () => {
  it('counts the word messages live in the short line while the answer streams', async () => {
    const stream = openStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    act(() => stream.send(PIECES));
    expect(noTokens()).toBe(true);

    act(() => stream.send({ kind: 'token', text: 'An' }));
    screen.getByText(lineOf(GUESS_LINE_TITLE, NO_TOKENS_TEXT, '1', NO_TOKENS_TEXT));

    act(() => stream.send({ kind: 'token', text: ' agent' }));
    act(() => stream.send({ kind: 'token', text: ' is' }));
    screen.getByText(lineOf(GUESS_LINE_TITLE, NO_TOKENS_TEXT, '3', NO_TOKENS_TEXT));

    await act(async () => {
      stream.send(DONE);
      stream.end();
    });
    screen.getByText(lineOf(GUESS_LINE_TITLE, NO_TOKENS_TEXT, '3', NO_TOKENS_TEXT));
  });

  it('shows the RAG prompt guess at once, with 0 for the answer before any word', async () => {
    const stream = openStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    act(() => stream.send(PIECES));
    act(() => stream.send(ESTIMATE));

    screen.getByText(lineOf(GUESS_LINE_TITLE, GUESS_PROMPT, '0', '130'));
    await act(async () => {
      stream.end();
    });
  });

  it('shows the guess total once both guesses are there', async () => {
    const stream = openStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    act(() => stream.send(PIECES));
    act(() => stream.send(ESTIMATE));
    act(() => stream.send({ kind: 'token', text: 'An' }));

    screen.getByText(lineOf(GUESS_LINE_TITLE, GUESS_PROMPT, '1', '131'));
    await act(async () => {
      stream.end();
    });
  });

  it('shows the real numbers from Ollama in the line once they come', async () => {
    streams([
      PIECES,
      ESTIMATE,
      { kind: 'token', text: 'An' },
      { kind: 'token', text: ' agent' },
      { kind: 'usage', prompt_tokens: 120, answer_tokens: 2 },
      DONE,
    ]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('agents');

    screen.getByText(lineOf(REAL_LINE_TITLE, '120', '2', '122'));
    expect(screen.queryByText(/\(about\)/)).toBeNull();
  });

  it('shows the full table on hover, with the guesses and the counts from Ollama', async () => {
    streams([
      PIECES,
      ESTIMATE,
      { kind: 'token', text: 'An' },
      { kind: 'token', text: ' agent' },
      { kind: 'usage', prompt_tokens: 120, answer_tokens: 2 },
      DONE,
    ]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    expect(screen.queryByText(GUESS_HEADER)).toBeNull();

    hover(lineOf(REAL_LINE_TITLE, '120', '2', '122'));

    expect(headerRow()).toEqual([TOKENS_TITLE, PROMPT_ROW, QUESTION_COLUMN, PIECES_COLUMN, PROJECT_COLUMN, HISTORY_COLUMN, ANSWER_ROW, TOTAL_ROW]);
    expect(row(GUESS_HEADER)).toEqual(['130', '2', '132']);
    expect(row(REAL_HEADER)).toEqual(['120', '2', '122']);
  });

  it('shows the four prompt parts lighter, in the header and the body', async () => {
    streams([PIECES, ESTIMATE, { kind: 'token', text: 'An' }, { kind: 'usage', prompt_tokens: 120, answer_tokens: 1 }, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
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

  it('shows the short line again when the mouse leaves the box', async () => {
    streams([PIECES, ESTIMATE, { kind: 'token', text: 'Hi' }, { kind: 'usage', prompt_tokens: 120, answer_tokens: 1 }, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    const line = lineOf(REAL_LINE_TITLE, '120', '1', '121');

    const box = hover(line);
    expect(screen.queryByText(line)).toBeNull();
    screen.getByText(GUESS_HEADER);

    fireEvent.mouseLeave(box);
    screen.getByText(line);
    expect(screen.queryByText(GUESS_HEADER)).toBeNull();
  });

  it('shows the table on hover while the answer streams', async () => {
    const stream = openStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    act(() => stream.send(PIECES));
    act(() => stream.send(ESTIMATE));

    hover(lineOf(GUESS_LINE_TITLE, GUESS_PROMPT, '0', '130'));

    expect(row(GUESS_HEADER)).toEqual(['130', '0', '130']);
    expect(row(REAL_HEADER)).toEqual([NO_TOKENS_TEXT, NO_TOKENS_TEXT, NO_TOKENS_TEXT]);
    await act(async () => {
      stream.end();
    });
  });

  it('shows unknown for a missing prompt count, and no real total', async () => {
    streams([
      PIECES,
      { kind: 'token', text: 'Hi' },
      { kind: 'usage', prompt_tokens: null, answer_tokens: 1 },
      DONE,
    ]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    const line = lineOf(REAL_LINE_TITLE, UNKNOWN_TOKENS_TEXT, '1', NO_TOKENS_TEXT);
    screen.getByText(line);

    hover(line);

    expect(row(GUESS_HEADER)).toEqual([NO_TOKENS_TEXT, '1', NO_TOKENS_TEXT]);
    expect(row(REAL_HEADER)).toEqual([UNKNOWN_TOKENS_TEXT, '1', NO_TOKENS_TEXT]);
  });

  it('shows no token line when the LLM sent no words', async () => {
    streams([PIECES, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('agents');

    expect(noTokens()).toBe(true);
  });

  it('a new question starts with no numbers; the earlier pair keeps its line', async () => {
    streams([PIECES, ESTIMATE, { kind: 'token', text: 'Hi' }, { kind: 'usage', prompt_tokens: 120, answer_tokens: 1 }, DONE]);
    const stream = openStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    screen.getByText(lineOf(REAL_LINE_TITLE, '120', '1', '121'));

    await ask('agents again');
    act(() => stream.send(PIECES));

    expect(screen.getAllByText(/^Token usage/).map((line) => line.textContent)).toEqual([lineOf(REAL_LINE_TITLE, '120', '1', '121')]);
    await act(async () => {
      stream.end();
    });
  });
});
