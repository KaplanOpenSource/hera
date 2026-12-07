import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { ChatPanel, SEND_PROJECT_TEXT } = await import('../src/components/chat/ChatPanel');
const { GUESS_LINE_TITLE, REAL_LINE_TITLE } = await import('../src/components/chat/ChatTokens');
const { GUESS_HEADER, REAL_HEADER, NO_TOKENS_TEXT } = await import('../src/components/chat/ChatTokensTable');
const { NO_PROJECT, useProjectStore } = await import('../src/stores/useProjectStore');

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

// The project cell in the table row with this name.
const projectCell = (name: string) => {
  return screen.getByText(name).closest('tr')!.querySelectorAll('td')[1].textContent;
};

beforeEach(() => {
  vi.clearAllMocks();
  ({ postJsonLines } = mockApiCall());
  useProjectStore.setState({ currProjectName: 'RISK_DEMO' });
});

afterEach(() => {
  cleanup();
  useProjectStore.setState({ currProjectName: NO_PROJECT });
});

describe('ChatPanel project details', () => {
  it('has the switch on by default and sends the open project name', async () => {
    streams([PIECES, DONE]);
    render(<ChatPanel />);

    expect((screen.getByLabelText(SEND_PROJECT_TEXT) as HTMLInputElement).checked).toBe(true);
    await ask('what now?');

    expect(sentBody()).toEqual({ question: 'what now?', llm: true, projectName: 'RISK_DEMO' });
  });

  it('sends no project name when the switch is off', async () => {
    streams([PIECES, DONE]);
    render(<ChatPanel />);

    fireEvent.click(screen.getByLabelText(SEND_PROJECT_TEXT));
    await ask('what now?');

    expect(sentBody()).toEqual({ question: 'what now?', llm: true });
  });

  it('sends no project name when no project is open', async () => {
    useProjectStore.setState({ currProjectName: NO_PROJECT });
    streams([PIECES, DONE]);
    render(<ChatPanel />);

    await ask('what now?');

    expect(sentBody()).toEqual({ question: 'what now?', llm: true });
  });

  it('shows the project guess in the line and in the table', async () => {
    streams([PIECES, { kind: 'prompt_estimate', prompt_tokens: 411, project_tokens: 180 }, { kind: 'token', text: 'Hi' }, DONE]);
    render(<ChatPanel />);
    await ask('what now?');
    const line = `${GUESS_LINE_TITLE}: 411 (project 180) + 1 = 412`;

    fireEvent.mouseEnter(screen.getByText(line).closest('.MuiPaper-root')!);

    expect(projectCell(GUESS_HEADER)).toBe('180');
    expect(projectCell(REAL_HEADER)).toBe(NO_TOKENS_TEXT);
  });

  it('keeps the project guess, marked about, once the real numbers come', async () => {
    streams([
      PIECES,
      { kind: 'prompt_estimate', prompt_tokens: 411, project_tokens: 180 },
      { kind: 'token', text: 'Hi' },
      { kind: 'usage', prompt_tokens: 400, answer_tokens: 1 },
      DONE,
    ]);
    render(<ChatPanel />);

    await ask('what now?');

    screen.getByText(`${REAL_LINE_TITLE}: 400 (project about 180) + 1 = 401`);
  });

  it('shows no project part without a project', async () => {
    streams([PIECES, { kind: 'prompt_estimate', prompt_tokens: 411, project_tokens: null }, { kind: 'token', text: 'Hi' }, DONE]);
    render(<ChatPanel />);
    await ask('what now?');
    const line = `${GUESS_LINE_TITLE}: 411 + 1 = 412`;

    fireEvent.mouseEnter(screen.getByText(line).closest('.MuiPaper-root')!);

    expect(projectCell(GUESS_HEADER)).toBe(NO_TOKENS_TEXT);
  });
});
