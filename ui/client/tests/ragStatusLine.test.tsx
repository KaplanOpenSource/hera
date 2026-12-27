import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { LlmStatusIndicator, LLM_POLL_MS } = await import('../src/components/header/LlmStatusIndicator');

let getJson: ReturnType<typeof vi.fn>;

const llama3 = { name: 'llama3', ready: true, downloading: false, total: 0, completed: 0, error: null };

// A status answer with Ollama up, the llama3 model, and the given RAG part.
const withRag = (rag: object | null, models: object[] = [llama3]) => {
  return { ollama: true, models, rag };
};

// Lets the pending status call answer and React render it.
const settle = async () => {
  await act(async () => {
    await vi.advanceTimersByTimeAsync(0);
  });
};

const waitPolls = async (count: number) => {
  await act(async () => {
    await vi.advanceTimersByTimeAsync(count * LLM_POLL_MS);
  });
};

beforeEach(() => {
  vi.clearAllMocks();
  vi.useFakeTimers();
  ({ getJson } = mockApiCall());
});

afterEach(() => {
  cleanup();
  vi.useRealTimers();
});

describe('LlmStatusIndicator RAG line', () => {
  it('shows no RAG line and stops asking when there is no RAG', async () => {
    getJson.mockResolvedValue(withRag(null));

    const { container } = render(<LlmStatusIndicator />);
    await settle();
    await waitPolls(3);

    expect(container.textContent).toBe('LLM: llama3, ready');
    expect(getJson).toHaveBeenCalledTimes(1);
  });

  it('says the RAG is not running yet and asks every 2 s until it is up', async () => {
    getJson
      .mockResolvedValueOnce(withRag({ up: false, model: null }))
      .mockResolvedValueOnce(withRag({ up: false, model: null }))
      .mockResolvedValue(withRag({ up: true, model: 'llama3' }));

    render(<LlmStatusIndicator />);
    await settle();
    expect(screen.getByText('RAG: not running yet (it may still be building its index)')).toBeTruthy();

    await waitPolls(1);
    expect(getJson).toHaveBeenCalledTimes(2);

    await waitPolls(1);
    expect(screen.getByText('RAG: ready, uses llama3')).toBeTruthy();

    await waitPolls(3);
    expect(getJson).toHaveBeenCalledTimes(3);
  });

  it('says the RAG is ready below the model line when its model is ready', async () => {
    getJson.mockResolvedValue(withRag({ up: true, model: 'llama3' }));

    const { container } = render(<LlmStatusIndicator />);
    await settle();

    expect(container.textContent).toBe('LLM: llama3, ready' + 'RAG: ready, uses llama3');
  });

  it('matches a model Ollama names with ":latest"', async () => {
    getJson.mockResolvedValue(withRag({ up: true, model: 'llama3' }, [{ ...llama3, name: 'llama3:latest' }]));

    render(<LlmStatusIndicator />);
    await settle();

    expect(screen.getByText('RAG: ready, uses llama3')).toBeTruthy();
  });

  it('says the RAG model is not downloaded when no ready model has its name', async () => {
    getJson.mockResolvedValue(withRag({ up: true, model: 'phi3' }));

    render(<LlmStatusIndicator />);
    await settle();
    await waitPolls(3);

    expect(screen.getByText('RAG: ready, but its model phi3 is not downloaded')).toBeTruthy();
    expect(getJson).toHaveBeenCalledTimes(1);
  });

  it('says the RAG model is not downloaded while it still downloads', async () => {
    getJson.mockResolvedValue(withRag(
      { up: true, model: 'llama3' },
      [{ ...llama3, ready: false, downloading: true, total: 10, completed: 1 }],
    ));

    render(<LlmStatusIndicator />);
    await settle();

    expect(screen.getByText('RAG: ready, but its model llama3 is not downloaded')).toBeTruthy();
  });

  it('stops asking once unmounted while the RAG is not up', async () => {
    getJson.mockResolvedValue(withRag({ up: false, model: null }));

    const { unmount } = render(<LlmStatusIndicator />);
    await settle();
    unmount();
    await waitPolls(3);

    expect(getJson).toHaveBeenCalledTimes(1);
  });
});
