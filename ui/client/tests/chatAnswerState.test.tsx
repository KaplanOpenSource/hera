import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { ChatPanel } = await import('../src/components/chat/ChatPanel');
const { SEARCH_FAILED_TEXT, CUT_TEXT, STOPPED_TEXT } = await import('../src/components/chat/chatTexts');
const { useChatStore } = await import('../src/stores/useChatStore');

let postJsonLines: ReturnType<typeof vi.fn>;

// The next chat call sends these messages, then ends.
const streams = (messages: object[], ok = true) => {
  postJsonLines.mockImplementationOnce(async (_path: string, _body: object, onMessage: (message: object) => void) => {
    for (const message of messages) {
      onMessage(message);
    }
    return ok;
  });
};

// The next chat call stays open, even after Stop, until the test ends it.
const lateStream = () => {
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

const stop = async () => {
  await act(async () => {
    fireEvent.click(screen.getByRole('button', { name: 'Stop' }));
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

describe('ChatPanel answer state', () => {
  it('Stop hides the progress bar and shows Stopped at once, before the stream closes', async () => {
    lateStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('agents');
    expect(screen.getByRole('progressbar')).toBeTruthy();

    await stop();

    expect(screen.queryByRole('progressbar')).toBeNull();
    expect(screen.getByText(STOPPED_TEXT)).toBeTruthy();
    expect(screen.getByPlaceholderText('Ask about Hera').hasAttribute('disabled')).toBe(false);
  });

  it('a new question after Stop is not changed by the old stream', async () => {
    const old = lateStream();
    const next = lateStream();
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('first');
    act(() => old.send({ kind: 'token', text: 'Old' }));
    await stop();
    await ask('second');

    await act(async () => {
      old.send({ kind: 'token', text: ' late' });
      old.send({ kind: 'error', error: 'old error' });
      old.end();
    });

    const pairs = useChatStore.getState().chats['chat-1'];
    expect(pairs[0].answer).toBe('Old');
    expect(pairs[1].answer).toBe('');
    expect(pairs[1].tokens.liveCount).toBe(0);
    expect(screen.queryByText('old error')).toBeNull();
    // Only the first, stopped turn says Stopped.
    expect(screen.getAllByText(STOPPED_TEXT)).toHaveLength(1);
    expect(pairs[0].answerState).toBe('stopped');
    expect(screen.getByRole('progressbar')).toBeTruthy();
    expect(screen.getByRole('button', { name: 'Stop' })).toBeTruthy();

    act(() => next.send({ kind: 'token', text: 'New' }));
    await act(async () => {
      next.send({ kind: 'done' });
      next.end();
    });
    expect(useChatStore.getState().chats['chat-1'][1].answer).toBe('New');
    expect(screen.queryByRole('progressbar')).toBeNull();
  });

  it('shows the failed text', async () => {
    streams([], false);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('q');
    expect(screen.getByText(SEARCH_FAILED_TEXT)).toBeTruthy();
    expect(screen.queryByRole('progressbar')).toBeNull();
  });

  it('shows the cut text', async () => {
    streams([{ kind: 'token', text: 'An' }]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('q');
    expect(screen.getByText(CUT_TEXT)).toBeTruthy();
    expect(screen.queryByText(SEARCH_FAILED_TEXT)).toBeNull();
  });

  it('shows the error text', async () => {
    streams([{ kind: 'error', error: 'The RAG is not running yet.' }]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('q');
    expect(screen.getByText('The RAG is not running yet.')).toBeTruthy();
    expect(screen.queryByText(CUT_TEXT)).toBeNull();
    expect(screen.queryByText(SEARCH_FAILED_TEXT)).toBeNull();
  });
});
