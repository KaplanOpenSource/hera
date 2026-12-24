import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup, act } from '@testing-library/react';
import { mockApiCall } from './helpers/mockApiCall';

const { LlmStatusIndicator, LLM_POLL_MS } = await import('../src/components/header/LlmStatusIndicator');

let getJson: ReturnType<typeof vi.fn>;

const base = { name: 'llama3', ready: false, downloading: false, total: 0, completed: 0, error: null };

// A status answer with Ollama up and the given models.
const withModels = (...models: object[]) => {
  return { ollama: true, models };
};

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
    getJson.mockResolvedValue({ ollama: false, models: [base] });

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

  it('shows the model as ready and stops asking', async () => {
    getJson.mockResolvedValue(withModels({ ...base, ready: true }));

    render(<LlmStatusIndicator />);
    await settle();
    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });

    expect(screen.getByText('LLM: llama3, ready')).toBeTruthy();
    expect(getJson).toHaveBeenCalledTimes(1);
  });

  it('shows the percent while downloading and asks every 2 s until ready', async () => {
    getJson
      .mockResolvedValueOnce(withModels({ ...base, downloading: true, total: 4000, completed: 1000 }))
      .mockResolvedValueOnce(withModels({ ...base, downloading: true, total: 3000, completed: 2052.36 }))
      .mockResolvedValue(withModels({ ...base, ready: true }));

    render(<LlmStatusIndicator />);
    await settle();
    expect(screen.getByText('LLM: llama3, downloading 25.000% (0.0 GB of 0.0 GB)')).toBeTruthy();

    await act(async () => {
      await vi.advanceTimersByTimeAsync(LLM_POLL_MS);
    });
    expect(screen.getByText('LLM: llama3, downloading 68.412% (0.0 GB of 0.0 GB)')).toBeTruthy();

    await act(async () => {
      await vi.advanceTimersByTimeAsync(LLM_POLL_MS);
    });
    expect(screen.getByText('LLM: llama3, ready')).toBeTruthy();

    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });
    expect(getJson).toHaveBeenCalledTimes(3);
  });

  it('says the size is not known before Ollama reports it', async () => {
    getJson.mockResolvedValue(withModels({ ...base, downloading: true }));

    render(<LlmStatusIndicator />);
    await settle();

    expect(screen.getByText('LLM: llama3, downloading, size not known yet')).toBeTruthy();
  });

  it('shows a warning with the message on error and stops asking', async () => {
    getJson.mockResolvedValue(withModels({ ...base, error: 'pull model manifest: file does not exist' }));

    render(<LlmStatusIndicator />);
    await settle();
    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });

    expect(screen.getByText('LLM: llama3, download failed: pull model manifest: file does not exist')).toBeTruthy();
    expect(getJson).toHaveBeenCalledTimes(1);
  });

  it('shows the downloaded and total size', async () => {
    getJson.mockResolvedValue(withModels({ ...base, downloading: true, total: 4.7e9, completed: 3.2e9 }));

    render(<LlmStatusIndicator />);
    await settle();

    expect(screen.getByText('LLM: llama3, downloading 68.085% (3.2 GB of 4.7 GB)')).toBeTruthy();
  });

  it('shows one line per model and asks again while one downloads', async () => {
    getJson
      .mockResolvedValueOnce(withModels(
        { ...base, ready: true },
        { ...base, name: 'phi3', downloading: true, total: 2e9, completed: 1e9 },
      ))
      .mockResolvedValue(withModels({ ...base, ready: true }, { ...base, name: 'phi3', ready: true }));

    render(<LlmStatusIndicator />);
    await settle();
    expect(screen.getByText('LLM: llama3, ready')).toBeTruthy();
    expect(screen.getByText('LLM: phi3, downloading 50.000% (1.0 GB of 2.0 GB)')).toBeTruthy();

    await act(async () => {
      await vi.advanceTimersByTimeAsync(LLM_POLL_MS);
    });
    expect(screen.getByText('LLM: phi3, ready')).toBeTruthy();
    expect(getJson).toHaveBeenCalledTimes(2);
  });

  it('stops asking once unmounted', async () => {
    getJson.mockResolvedValue(withModels({ ...base, downloading: true, total: 10, completed: 1 }));

    const { unmount } = render(<LlmStatusIndicator />);
    await settle();
    unmount();
    await act(async () => {
      await vi.advanceTimersByTimeAsync(3 * LLM_POLL_MS);
    });

    expect(getJson).toHaveBeenCalledTimes(1);
  });
});
