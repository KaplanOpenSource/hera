// @vitest-environment node
import { describe, it, expect, vi, beforeEach } from 'vitest';
import { mockApiCall } from './helpers/mockApiCall';

const { serverApi } = await import('../src/api/api');

let getJson: ReturnType<typeof vi.fn>;
let postJson: ReturnType<typeof vi.fn>;
let getBytes: ReturnType<typeof vi.fn>;
let postJsonLines: ReturnType<typeof vi.fn>;

beforeEach(() => {
  vi.clearAllMocks();
  ({ getJson, postJson, getBytes, postJsonLines } = mockApiCall());
});

describe('serverApi.init', () => {
  it('asks for no project when none is wanted', async () => {
    getJson.mockResolvedValueOnce({ ready: true, projects: ['A'] });

    expect(await serverApi.init()).toEqual({ ready: true, projects: ['A'] });
    expect(getJson).toHaveBeenCalledWith('/init', {}, { label: 'init' });
  });

  it('sends the wanted project', async () => {
    getJson.mockResolvedValueOnce({ ready: false });

    await serverApi.init('Alpha');

    expect(getJson).toHaveBeenCalledWith('/init', { project: 'Alpha' }, { label: 'init' });
  });

  it('returns null when the call failed', async () => {
    getJson.mockResolvedValueOnce(null);

    expect(await serverApi.init()).toBeNull();
  });
});

describe('serverApi.cors', () => {
  it('asks quietly and returns the origins', async () => {
    getJson.mockResolvedValueOnce({ origins: ['http://a'] });

    expect(await serverApi.cors()).toEqual({ origins: ['http://a'] });
    expect(getJson).toHaveBeenCalledWith('/cors', {}, { label: 'cors', silent: true });
  });

  it('returns null when the call failed', async () => {
    getJson.mockResolvedValueOnce(null);

    expect(await serverApi.cors()).toBeNull();
  });
});

describe('serverApi.llmStatus', () => {
  it('asks quietly and returns the status', async () => {
    const status = {
      ollama: true,
      models: [{ name: 'llama3', ready: true, downloading: false, total: 0, completed: 0, error: null }],
      rag: { up: true, model: 'llama3' },
    };
    getJson.mockResolvedValueOnce(status);

    expect(await serverApi.llmStatus()).toEqual(status);
    expect(getJson).toHaveBeenCalledWith('/llm/status', {}, { label: 'llm status', silent: true });
  });
});

describe('serverApi.llmChat', () => {
  it('posts the question and the llm flag, and streams the messages', async () => {
    const onMessage = vi.fn();
    const signal = new AbortController().signal;
    postJsonLines.mockResolvedValueOnce(true);

    expect(await serverApi.llmChat('agents', true, onMessage, signal)).toBe(true);
    expect(postJsonLines).toHaveBeenCalledWith('/llm/chat', { question: 'agents', llm: true }, onMessage, signal,
      { label: 'llm chat' });
  });

  it('returns false when the call failed', async () => {
    postJsonLines.mockResolvedValueOnce(false);

    expect(await serverApi.llmChat('agents', false, vi.fn(), new AbortController().signal)).toBe(false);
  });
});

describe('serverApi.ensureJupyter', () => {
  it('sends the folder and the theme, and returns the port', async () => {
    postJson.mockResolvedValueOnce({ port: 8888, root_dir: '/data' });

    expect(await serverApi.ensureJupyter('/data', true)).toEqual({ port: 8888, root_dir: '/data' });
    expect(postJson).toHaveBeenCalledWith('/jupyter/ensure', { root_dir: '/data', dark: true },
      { label: 'jupyter ensure' });
  });

  it('returns null when the call failed', async () => {
    postJson.mockResolvedValueOnce(null);

    expect(await serverApi.ensureJupyter('/data', false)).toBeNull();
  });
});

describe('serverApi.hgt', () => {
  it('asks /hgt for the file and returns its GeoTIFF bytes', async () => {
    const bytes = new ArrayBuffer(4);
    getBytes.mockResolvedValueOnce(bytes);

    expect(await serverApi.hgt('/data/N33E035.hgt')).toBe(bytes);
    expect(getBytes).toHaveBeenCalledWith('/hgt', { path: '/data/N33E035.hgt' }, { label: 'hgt' });
  });

  it('returns null when the call failed', async () => {
    getBytes.mockResolvedValueOnce(null);

    expect(await serverApi.hgt('/missing.hgt')).toBeNull();
  });
});
