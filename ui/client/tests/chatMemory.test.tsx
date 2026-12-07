import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { ChatPanel, NEW_CHAT_TEXT, OLDER_NOT_SENT_TEXT, SEND_PROJECT_TEXT } = await import('../src/components/chat/ChatPanel');
const { GUESS_LINE_TITLE } = await import('../src/components/chat/ChatTokens');
const { GUESS_HEADER } = await import('../src/components/chat/ChatTokensTable');
const { NO_PROJECT, useProjectStore } = await import('../src/stores/useProjectStore');
const { useChatStore } = await import('../src/stores/useChatStore');

let postJsonLines: ReturnType<typeof vi.fn>;

const PIECES = { kind: 'pieces', chunks: [{ source: 's', section: 'x', chunk_type: 'doc', metadata: {}, score: 0.5, excerpt: 'e' }] };
const DONE = { kind: 'done' };

// The next chat call sends these messages, then ends.
const streams = (messages: object[]) => {
  postJsonLines.mockImplementationOnce(async (_path: string, _body: object, onMessage: (message: object) => void) => {
    for (const message of messages) {
      onMessage(message);
    }
    return true;
  });
};

// The next chat call answers this text.
const answers = (text: string) => {
  streams([PIECES, { kind: 'token', text }, DONE]);
};

// Types the question and presses Enter, then lets the answer render.
const ask = async (question: string) => {
  const box = screen.getByPlaceholderText('Ask about Hera');
  fireEvent.change(box, { target: { value: question } });
  await act(async () => {
    fireEvent.keyDown(box, { key: 'Enter' });
  });
};

// The body of the chat call with this number, from 0.
const sentBody = (call: number) => {
  return postJsonLines.mock.calls[call][1];
};

const newChatButton = () => {
  return screen.getByRole('button', { name: NEW_CHAT_TEXT }) as HTMLButtonElement;
};

beforeEach(() => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
});

afterEach(() => {
  cleanup();
  useProjectStore.setState({ currProjectName: NO_PROJECT });
  useChatStore.setState({ projectName: NO_PROJECT, pairs: [] });
});

describe('ChatPanel chat memory', () => {
  it('keeps and shows all question and answer pairs', async () => {
    answers('A gas.');
    answers('It spreads.');
    render(<ChatPanel />);

    await ask('what is an agent?');
    await ask('and after that?');

    for (const text of ['what is an agent?', 'A gas.', 'and after that?', 'It spreads.']) {
      screen.getByText(text);
    }
    expect(useChatStore.getState().pairs).toMatchObject([
      { question: 'what is an agent?', answer: 'A gas.' },
      { question: 'and after that?', answer: 'It spreads.' },
    ]);
  });

  it('sends the earlier pairs, oldest first, with each new question', async () => {
    answers('A gas.');
    answers('It spreads.');
    answers('Done.');
    render(<ChatPanel />);

    await ask('one');
    await ask('two');
    await ask('three');

    expect(sentBody(0)).toEqual({ question: 'one', llm: true });
    expect(sentBody(1).history).toEqual([{ question: 'one', answer: 'A gas.' }]);
    expect(sentBody(2).history).toEqual([{ question: 'one', answer: 'A gas.' }, { question: 'two', answer: 'It spreads.' }]);
  });

  it('does not send a pair with no answer text', async () => {
    streams([{ kind: 'error', error: 'The RAG is not running yet.' }]);
    answers('A gas.');
    render(<ChatPanel />);

    await ask('one');
    await ask('two');

    expect(sentBody(1)).toEqual({ question: 'two', llm: true });
  });

  it('clears the question box after asking', async () => {
    answers('A gas.');
    render(<ChatPanel />);

    await ask('one');

    expect((screen.getByPlaceholderText('Ask about Hera') as HTMLTextAreaElement).value).toBe('');
  });

  it('New chat clears the chat, and the next question goes alone', async () => {
    answers('A gas.');
    answers('Hi.');
    render(<ChatPanel />);
    expect(newChatButton().disabled).toBe(true);
    await ask('one');

    fireEvent.click(newChatButton());

    expect(screen.queryByText('one')).toBeNull();
    expect(screen.queryByText('A gas.')).toBeNull();
    expect(newChatButton().disabled).toBe(true);
    await ask('two');
    expect(sentBody(1)).toEqual({ question: 'two', llm: true });
  });

  it('opening another project starts a new chat', async () => {
    useProjectStore.setState({ currProjectName: 'RISK_DEMO' });
    answers('A gas.');
    answers('Hi.');
    render(<ChatPanel />);
    fireEvent.click(screen.getByLabelText(SEND_PROJECT_TEXT));
    await ask('one');

    act(() => {
      useProjectStore.setState({ currProjectName: 'OTHER' });
    });

    expect(screen.queryByText('one')).toBeNull();
    expect(useChatStore.getState()).toMatchObject({ projectName: 'OTHER', pairs: [] });
    await ask('two');
    expect(sentBody(1)).toEqual({ question: 'two', llm: true });
  });

  it('keeps the chat when the tab opens again on the same project', async () => {
    answers('A gas.');
    render(<ChatPanel />);
    await ask('one');
    cleanup();

    render(<ChatPanel />);

    screen.getByText('one');
    screen.getByText('A gas.');
  });

  it('says so when the RAG left out older pairs', async () => {
    answers('A gas.');
    answers('It spreads.');
    streams([PIECES, { kind: 'prompt_estimate', prompt_tokens: 300, pieces_tokens: 100, project_tokens: null, history_tokens: 20, history_pairs: 1 }, DONE]);
    render(<ChatPanel />);
    await ask('one');
    await ask('two');

    await ask('three');

    screen.getByText(OLDER_NOT_SENT_TEXT);
  });

  it('says nothing when the RAG put all pairs in', async () => {
    answers('A gas.');
    streams([PIECES, { kind: 'prompt_estimate', prompt_tokens: 300, pieces_tokens: 100, project_tokens: null, history_tokens: 20, history_pairs: 1 }, DONE]);
    render(<ChatPanel />);
    await ask('one');

    await ask('two');

    expect(screen.queryByText(OLDER_NOT_SENT_TEXT)).toBeNull();
  });

  it('shows the earlier chat part in the token line and the table', async () => {
    answers('A gas.');
    streams([PIECES, { kind: 'prompt_estimate', prompt_tokens: 300, pieces_tokens: 100, project_tokens: null, history_tokens: 20, history_pairs: 1 }, { kind: 'token', text: 'Hi' }, DONE]);
    render(<ChatPanel />);
    await ask('one');
    await ask('two');
    const line = `${GUESS_LINE_TITLE}: 300 (180 + 100 + 20) + 1 = 301`;

    fireEvent.mouseEnter(screen.getByText(line).closest('.MuiPaper-root')!);

    const cells = screen.getByText(GUESS_HEADER).closest('tr')!.querySelectorAll('td');
    expect([cells[1].textContent, cells[2].textContent, cells[3].textContent, cells[4].textContent]).toEqual(['180', '100', '-', '20']);
  });

  it('an earlier pair keeps its own token line after the next question', async () => {
    streams([PIECES, { kind: 'prompt_estimate', prompt_tokens: 200, pieces_tokens: 100, project_tokens: null, history_tokens: null }, { kind: 'token', text: 'A gas.' }, DONE]);
    streams([PIECES, { kind: 'prompt_estimate', prompt_tokens: 300, pieces_tokens: 100, project_tokens: null, history_tokens: 20, history_pairs: 1 }, { kind: 'token', text: 'Hi' }, { kind: 'token', text: '!' }, DONE]);
    render(<ChatPanel />);
    await ask('one');

    await ask('two');

    screen.getByText(`${GUESS_LINE_TITLE}: 200 (100 + 100) + 1 = 201`);
    screen.getByText(`${GUESS_LINE_TITLE}: 300 (180 + 100 + 20) + 2 = 302`);
  });

  it('does not send the token numbers to the server', async () => {
    streams([PIECES, { kind: 'prompt_estimate', prompt_tokens: 200, pieces_tokens: 100, project_tokens: null, history_tokens: null }, { kind: 'token', text: 'A gas.' }, DONE]);
    answers('Hi.');
    render(<ChatPanel />);
    await ask('one');

    await ask('two');

    expect(sentBody(1).history).toEqual([{ question: 'one', answer: 'A gas.' }]);
  });
});
