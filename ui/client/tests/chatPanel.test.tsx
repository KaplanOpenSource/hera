import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, fireEvent, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { ChatPanel, SEARCH_FAILED_TEXT, NO_PIECES_TEXT } = await import('../src/components/chat/ChatPanel');
const { PIECES_TITLE } = await import('../src/components/chat/ChatPiecesTable');

let postJson: ReturnType<typeof vi.fn>;

const CHUNK = {
  source: 'docs/toolkits/risk.md',
  section: 'Agents',
  chunk_type: 'doc',
  metadata: {},
  score: 0.8123,
  excerpt: 'An agent is a gas.',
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
  ({ postJson } = mockApiCall());
});

afterEach(() => {
  cleanup();
});

describe('ChatPanel', () => {
  it('sends the question and shows the pieces as a table', async () => {
    postJson.mockResolvedValueOnce({ query: 'agents', chunks: [CHUNK], error: null });
    render(<ChatPanel />);

    await ask('  agents ');

    expect(postJson).toHaveBeenCalledWith('/llm/search', { question: 'agents' }, { label: 'llm search' });
    for (const text of ['Score', 'Source', 'Section', 'Type', 'Excerpt', '0.812', 'docs/toolkits/risk.md', 'Agents', 'doc', 'An agent is a gas.']) {
      expect(screen.getByText(text)).toBeTruthy();
    }
  });

  it('folds and unfolds the pieces table, starting open', async () => {
    postJson.mockResolvedValueOnce({ query: 'agents', chunks: [CHUNK], error: null });
    render(<ChatPanel />);

    await ask('agents');
    const header = screen.getByRole('button', { name: `${PIECES_TITLE} (1)` });
    expect(header.getAttribute('aria-expanded')).toBe('true');

    fireEvent.click(header);
    expect(header.getAttribute('aria-expanded')).toBe('false');

    fireEvent.click(header);
    expect(header.getAttribute('aria-expanded')).toBe('true');
  });

  it('opens the pieces table again for a new answer', async () => {
    postJson.mockResolvedValue({ query: 'agents', chunks: [CHUNK], error: null });
    render(<ChatPanel />);

    await ask('agents');
    fireEvent.click(screen.getByRole('button', { name: `${PIECES_TITLE} (1)` }));
    await ask('agents');

    const header = screen.getByRole('button', { name: `${PIECES_TITLE} (1)` });
    expect(header.getAttribute('aria-expanded')).toBe('true');
  });

  it('shows the server error when the RAG is down', async () => {
    postJson.mockResolvedValueOnce({ query: 'q', chunks: [], error: 'The RAG is not running yet.' });
    render(<ChatPanel />);

    await ask('q');

    expect(screen.getByText('The RAG is not running yet.')).toBeTruthy();
    expect(screen.queryByText(NO_PIECES_TEXT)).toBeNull();
  });

  it('says the search failed when the call failed', async () => {
    postJson.mockResolvedValueOnce(null);
    render(<ChatPanel />);

    await ask('q');

    expect(screen.getByText(SEARCH_FAILED_TEXT)).toBeTruthy();
  });

  it('says so when nothing matched', async () => {
    postJson.mockResolvedValueOnce({ query: 'q', chunks: [], error: null });
    render(<ChatPanel />);

    await ask('q');

    expect(screen.getByText(NO_PIECES_TEXT)).toBeTruthy();
  });

  it('does not send an empty question', async () => {
    render(<ChatPanel />);

    await ask('   ');

    expect(postJson).not.toHaveBeenCalled();
  });

  it('does not send on Shift+Enter', async () => {
    render(<ChatPanel />);
    const box = screen.getByPlaceholderText('Ask about Hera');
    fireEvent.change(box, { target: { value: 'q' } });

    await act(async () => {
      fireEvent.keyDown(box, { key: 'Enter', shiftKey: true });
    });

    expect(postJson).not.toHaveBeenCalled();
  });
});
