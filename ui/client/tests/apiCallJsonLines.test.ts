// @vitest-environment node
import { describe, it, expect, vi, beforeEach } from 'vitest';

vi.mock('../src/shared/baseurl', () => ({ BASEURL: 'http://test' }));

const mockFetch = vi.fn();
global.fetch = mockFetch;

const { ApiCall } = await import('../src/api/ApiCall');

const started = vi.fn();
const finished = vi.fn();
const failed = vi.fn();
const reporter = { started, finished, failed };

// The protected method is reachable at run time; a test subclass opens it.
class TestApi extends ApiCall {
  lines(path: string, body: any, onMessage: (message: any) => void, signal: AbortSignal) {
    return this.postJsonLines(path, body, onMessage, signal, { label: 'chat' });
  }
}

// A streamed answer whose body comes in the given reads.
const streamAnswer = (reads: string[], contentType = 'application/x-ndjson') => {
  const encoder = new TextEncoder();
  let index = 0;
  return {
    ok: true,
    status: 200,
    headers: { get: () => contentType },
    body: {
      getReader: () => {
        return {
          read: async () => {
            if (index >= reads.length) {
              return { done: true, value: undefined };
            }
            index += 1;
            return { done: false, value: encoder.encode(reads[index - 1]) };
          },
        };
      },
    },
  };
};

let api: TestApi;

beforeEach(() => {
  vi.clearAllMocks();
  api = new TestApi(reporter);
});

describe('postJsonLines', () => {
  it('posts the body and gives each message, even ones cut across reads', async () => {
    mockFetch.mockResolvedValueOnce(streamAnswer([
      '{"kind":"pieces","chunks":[]}\n{"kind":"tok',
      'en","text":"Hi"}\n',
      '{"kind":"done"}',
    ]));
    const messages: any[] = [];

    const ok = await api.lines('/llm/chat', { question: 'q', llm: true }, (m) => messages.push(m), new AbortController().signal);

    expect(ok).toBe(true);
    expect(messages).toEqual([
      { kind: 'pieces', chunks: [] },
      { kind: 'token', text: 'Hi' },
      { kind: 'done' },
    ]);
    const [url, init] = mockFetch.mock.calls[0];
    expect(url).toBe('http://test/llm/chat');
    expect(init.method).toBe('POST');
    expect(JSON.parse(init.body)).toEqual({ question: 'q', llm: true });
  });

  it('passes an error message on like any other', async () => {
    mockFetch.mockResolvedValueOnce(streamAnswer(['{"kind":"error","error":"The RAG is down."}\n']));
    const messages: any[] = [];

    expect(await api.lines('/llm/chat', {}, (m) => messages.push(m), new AbortController().signal)).toBe(true);
    expect(messages).toEqual([{ kind: 'error', error: 'The RAG is down.' }]);
  });

  it('fails and reports when the answer is not JSON lines', async () => {
    mockFetch.mockResolvedValueOnce(streamAnswer([], 'text/html'));

    expect(await api.lines('/llm/chat', {}, vi.fn(), new AbortController().signal)).toBe(false);
    expect(failed).toHaveBeenCalledWith('chat: 200 text/html');
  });

  it('fails and reports the server message on a rejected call', async () => {
    mockFetch.mockResolvedValueOnce({
      ok: false,
      status: 422,
      headers: { get: () => 'application/json' },
      json: () => Promise.resolve({ detail: 'llm is missing' }),
    });

    expect(await api.lines('/llm/chat', {}, vi.fn(), new AbortController().signal)).toBe(false);
    expect(failed).toHaveBeenCalledWith('chat: llm is missing');
  });

  it('fails and reports when the server is not there', async () => {
    mockFetch.mockRejectedValueOnce(new Error('Failed to fetch'));

    expect(await api.lines('/llm/chat', {}, vi.fn(), new AbortController().signal)).toBe(false);
    expect(failed).toHaveBeenCalledWith('chat: stream error: Failed to fetch');
  });

  it('treats a stop as no failure', async () => {
    const controller = new AbortController();
    mockFetch.mockImplementationOnce(() => {
      controller.abort();
      return Promise.reject(new DOMException('aborted', 'AbortError'));
    });

    expect(await api.lines('/llm/chat', {}, vi.fn(), controller.signal)).toBe(true);
    expect(mockFetch.mock.calls[0][1].signal).toBe(controller.signal);
    expect(failed).not.toHaveBeenCalled();
  });
});
