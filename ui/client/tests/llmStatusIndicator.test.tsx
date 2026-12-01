import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { LlmStatusIndicator, LLM_POLL_MS } = await import('../src/components/header/LlmStatusIndicator');

let getJson: ReturnType<typeof vi.fn>;

const base = { ollama: true, model: 'llama3', ready: false, downloading: false, total: 0, completed: 0, error: null };

// Lets the pending status call answer and React render it.
const settle = async () => {
  await act(async () => {
    await vi.advanceTimersByTimeAsync(0);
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

describe('LlmStatusIndicator', () => {
  it('shows nothing and stops asking when there is no Ollama', async () => {
    getJson.mockResolvedValue({ ...base, ollama: false });

    const { container } = render(<LlmStatusIndicator />);
    await settle();
    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });

    expect(container.textContent).toBe('');
    expect(getJson).toHaveBeenCalledTimes(1);
    expect(getJson).toHaveBeenCalledWith('/llm/status', {}, { label: 'llm status', silent: true });
  });

  it('shows nothing when the call failed', async () => {
    getJson.mockResolvedValue(null);

    const { container } = render(<LlmStatusIndicator />);
    await settle();

    expect(container.textContent).toBe('');
  });

  it('shows a ready icon and stops asking', async () => {
    getJson.mockResolvedValue({ ...base, ready: true });

    render(<LlmStatusIndicator />);
    await settle();
    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });

    expect(screen.getByLabelText('LLM ready: llama3')).toBeTruthy();
    expect(getJson).toHaveBeenCalledTimes(1);
  });

  it('shows the percent while downloading and asks every 2 s until ready', async () => {
    getJson
      .mockResolvedValueOnce({ ...base, downloading: true, total: 4000, completed: 1000 })
      .mockResolvedValueOnce({ ...base, downloading: true, total: 3000, completed: 2052.36 })
      .mockResolvedValue({ ...base, ready: true });

    render(<LlmStatusIndicator />);
    await settle();
    expect(screen.getByText('llama3 25.000%')).toBeTruthy();

    await act(async () => {
      await vi.advanceTimersByTimeAsync(LLM_POLL_MS);
    });
    expect(screen.getByText('llama3 68.412%')).toBeTruthy();

    await act(async () => {
      await vi.advanceTimersByTimeAsync(LLM_POLL_MS);
    });
    expect(screen.getByLabelText('LLM ready: llama3')).toBeTruthy();

    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });
    expect(getJson).toHaveBeenCalledTimes(3);
  });

  it('shows 0% before the size is known', async () => {
    getJson.mockResolvedValue({ ...base, downloading: true });

    render(<LlmStatusIndicator />);
    await settle();

    expect(screen.getByText('llama3 0.000%')).toBeTruthy();
  });

  it('shows a warning with the message on error and stops asking', async () => {
    getJson.mockResolvedValue({ ...base, error: 'pull model manifest: file does not exist' });

    render(<LlmStatusIndicator />);
    await settle();
    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });

    expect(screen.getByText('LLM: pull model manifest: file does not exist')).toBeTruthy();
    expect(getJson).toHaveBeenCalledTimes(1);
  });

  it('stops asking once unmounted', async () => {
    getJson.mockResolvedValue({ ...base, downloading: true, total: 10, completed: 1 });

    const { unmount } = render(<LlmStatusIndicator />);
    await settle();
    unmount();
    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });

    expect(getJson).toHaveBeenCalledTimes(1);
  });
});
