import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { ChatPanel } = await import('../src/components/chat/ChatPanel');
const { SEARCH_FAILED_TEXT, NO_PIECES_TEXT, CUT_TEXT, STOPPED_TEXT } = await import('../src/components/chat/chatTexts');
const { PIECES_TITLE } = await import('../src/components/chat/ChatPiecesTable');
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

// The next chat call sends these messages, then ends.
const streams = (messages: object[], ok = true) => {
  postJsonLines.mockImplementationOnce(async (_path: string, _body: object, onMessage: (message: object) => void) => {
    for (const message of messages) {
      onMessage(message);
    }
    return ok;
  });
};

// The next chat call stays open; the test sends each message and ends it, or the Stop button aborts it.
const openStream = () => {
  const stream = { send: (_message: object) => { }, end: () => { } };
  postJsonLines.mockImplementationOnce((_path: string, _body: object, onMessage: (message: object) => void, signal: AbortSignal) => {
    stream.send = onMessage;
    return new Promise((resolve) => {
      stream.end = () => resolve(true);
      signal.addEventListener('abort', () => resolve(true));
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

beforeEach(() => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
});

afterEach(() => {
  cleanup();
  useChatStore.setState({ chats: {} });
});

describe('ChatPanel', () => {
  it('sends the question with the llm flag and shows the pieces as a table', async () => {
    streams([PIECES, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('  agents ');

    expect(postJsonLines.mock.calls[0][0]).toBe('/llm/chat');
    expect(postJsonLines.mock.calls[0][1]).toEqual({ question: 'agents', llm: true });
    for (const text of ['Score', 'Source', 'Section', 'Type', 'Excerpt', '0.812', 'docs/toolkits/risk.md', 'Agents', 'doc', 'An agent is a gas.']) {
      expect(screen.getByText(text)).toBeTruthy();
    }
  });

  it('shows the pieces, then the answer growing word by word', async () => {
    const stream = openStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');

    act(() => stream.send(PIECES));
    expect(screen.getByRole('button', { name: `${PIECES_TITLE} (1)` })).toBeTruthy();

    act(() => stream.send({ kind: 'token', text: 'An agent' }));
    expect(screen.getByText('An agent')).toBeTruthy();

    act(() => stream.send({ kind: 'token', text: ' is\na cloud.' }));
    expect(screen.getByText(/^An agent is\s+a cloud\.$/)).toBeTruthy();

    await act(async () => {
      stream.send(DONE);
      stream.end();
    });
    expect(screen.queryByRole('button', { name: 'Stop' })).toBeNull();
    expect(screen.queryByText(CUT_TEXT)).toBeNull();
  });

  it('starts the pieces table folded, and folds and unfolds it', async () => {
    streams([PIECES, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('agents');
    const header = screen.getByRole('button', { name: `${PIECES_TITLE} (1)` });
    expect(header.getAttribute('aria-expanded')).toBe('false');

    fireEvent.click(header);
    expect(header.getAttribute('aria-expanded')).toBe('true');

    fireEvent.click(header);
    expect(header.getAttribute('aria-expanded')).toBe('false');
  });

  it('gives a new answer its own folded pieces table', async () => {
    streams([PIECES, DONE]);
    streams([PIECES, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('agents');
    fireEvent.click(screen.getByRole('button', { name: `${PIECES_TITLE} (1)` }));
    await ask('agents');

    // Each turn keeps its own table; the first stays open, the new one starts folded.
    const headers = screen.getAllByRole('button', { name: `${PIECES_TITLE} (1)` });
    expect(headers).toHaveLength(2);
    expect(headers[0].getAttribute('aria-expanded')).toBe('true');
    expect(headers[1].getAttribute('aria-expanded')).toBe('false');
  });

  it('Stop ends the stream and keeps what came so far', async () => {
    const stream = openStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    act(() => stream.send(PIECES));
    act(() => stream.send({ kind: 'token', text: 'An agent' }));

    await act(async () => {
      fireEvent.click(screen.getByRole('button', { name: 'Stop' }));
    });

    const signal: AbortSignal = postJsonLines.mock.calls[0][3];
    expect(signal.aborted).toBe(true);
    expect(screen.getByText(STOPPED_TEXT)).toBeTruthy();
    expect(screen.getByText('An agent')).toBeTruthy();
    expect(screen.queryByText(CUT_TEXT)).toBeNull();
    expect(screen.getByRole('button', { name: 'Ask' })).toBeTruthy();
  });

  it('shows the error message from the stream', async () => {
    streams([{ kind: 'error', error: 'The RAG is not running yet.' }]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('q');

    expect(screen.getByText('The RAG is not running yet.')).toBeTruthy();
    expect(screen.queryByText(NO_PIECES_TEXT)).toBeNull();
    expect(screen.queryByText(CUT_TEXT)).toBeNull();
  });

  it('says so when the stream ends with no done', async () => {
    streams([PIECES, { kind: 'token', text: 'An' }]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('q');

    expect(screen.getByText(CUT_TEXT)).toBeTruthy();
  });

  it('says the search failed when the call failed', async () => {
    streams([], false);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('q');

    expect(screen.getByText(SEARCH_FAILED_TEXT)).toBeTruthy();
  });

  it('says so when nothing matched', async () => {
    streams([{ kind: 'pieces', chunks: [] }, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('q');

    expect(screen.getByText(NO_PIECES_TEXT)).toBeTruthy();
  });

  it('does not send an empty question', async () => {
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('   ');

    expect(postJsonLines).not.toHaveBeenCalled();
  });

  it('does not send on Shift+Enter', async () => {
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    const box = screen.getByPlaceholderText('Ask about Hera');
    fireEvent.change(box, { target: { value: 'q' } });

    await act(async () => {
      fireEvent.keyDown(box, { key: 'Enter', shiftKey: true });
    });

    expect(postJsonLines).not.toHaveBeenCalled();
  });
});
