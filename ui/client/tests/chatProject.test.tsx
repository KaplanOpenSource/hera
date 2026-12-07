import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { ChatPanel } = await import('../src/components/chat/ChatPanel');
const { SEND_PROJECT_TEXT } = await import('../src/components/chat/chatTexts');
const { GUESS_LINE_TITLE, REAL_LINE_TITLE } = await import('../src/components/chat/ChatTokens');
const { GUESS_HEADER, REAL_HEADER, NO_TOKENS_TEXT } = await import('../src/components/chat/ChatTokensTable');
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

// Types the question and presses Enter, then lets the answer render.
const ask = async (question: string) => {
  const box = screen.getByPlaceholderText('Ask about Hera');
  fireEvent.change(box, { target: { value: question } });
  await act(async () => {
    fireEvent.keyDown(box, { key: 'Enter' });
  });
};

// The body of the first chat call.
const sentBody = () => {
  return postJsonLines.mock.calls[0][1];
};

// The question + instructions, pieces and project cells in the table row with this name.
const partCells = (name: string) => {
  const cells = screen.getByText(name).closest('tr')!.querySelectorAll('td');
  return [cells[1].textContent, cells[2].textContent, cells[3].textContent];
};

const WITH_PROJECT = { kind: 'prompt_estimate', prompt_tokens: 1121, pieces_tokens: 200, project_tokens: 800 };
const NO_PROJECT_ESTIMATE = { kind: 'prompt_estimate', prompt_tokens: 321, pieces_tokens: 200, project_tokens: null };

beforeEach(() => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
  useProjectStore.setState({ currProjectName: 'RISK_DEMO' });
});

afterEach(() => {
  cleanup();
  useChatStore.setState({ chats: {} });
  useProjectStore.setState({ currProjectName: NO_PROJECT });
});

describe('ChatPanel project details', () => {
  it('has the switch on by default and sends the open project name', async () => {
    streams([PIECES, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    expect((screen.getByLabelText(SEND_PROJECT_TEXT) as HTMLInputElement).checked).toBe(true);
    await ask('what now?');

    expect(sentBody()).toEqual({ question: 'what now?', llm: true, projectName: 'RISK_DEMO' });
  });

  it('sends no project name when the switch is off', async () => {
    streams([PIECES, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    fireEvent.click(screen.getByLabelText(SEND_PROJECT_TEXT));
    await ask('what now?');

    expect(sentBody()).toEqual({ question: 'what now?', llm: true });
  });

  it('sends no project name when no project is open', async () => {
    useProjectStore.setState({ currProjectName: NO_PROJECT });
    streams([PIECES, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('what now?');

    expect(sentBody()).toEqual({ question: 'what now?', llm: true });
  });

  it('splits the prompt guess into question + instructions, pieces and project, in the line and the table', async () => {
    streams([PIECES, WITH_PROJECT, { kind: 'token', text: 'Hi' }, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('what now?');
    const line = `${GUESS_LINE_TITLE}: 1121 (121 + 200 + 800) + 1 = 1122`;

    fireEvent.mouseEnter(screen.getByText(line).closest('.MuiPaper-root')!);

    expect(partCells(GUESS_HEADER)).toEqual(['121', '200', '800']);
    expect(partCells(REAL_HEADER)).toEqual([NO_TOKENS_TEXT, NO_TOKENS_TEXT, NO_TOKENS_TEXT]);
  });

  it('shows no prompt parts once the real numbers come', async () => {
    streams([PIECES, WITH_PROJECT, { kind: 'token', text: 'Hi' }, { kind: 'usage', prompt_tokens: 1155, answer_tokens: 1 }, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);

    await ask('what now?');

    screen.getByText(`${REAL_LINE_TITLE}: 1155 + 1 = 1156`);
  });

  it('shows only two prompt parts without a project', async () => {
    streams([PIECES, NO_PROJECT_ESTIMATE, { kind: 'token', text: 'Hi' }, DONE]);
    render(<ChatPanel chatId="chat-1" onNewChat={() => {}} />);
    await ask('what now?');
    const line = `${GUESS_LINE_TITLE}: 321 (121 + 200) + 1 = 322`;

    fireEvent.mouseEnter(screen.getByText(line).closest('.MuiPaper-root')!);

    expect(partCells(GUESS_HEADER)).toEqual(['121', '200', NO_TOKENS_TEXT]);
  });
});
