import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup, waitFor, act } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';

const mockFetchInit = vi.fn();
const mockNavigate = vi.fn();
vi.mock('../src/io/fetchInit', () => ({
  fetchInit: (...args: any[]) => mockFetchInit(...args),
}));
vi.mock('react-router-dom', async () => {
  const actual = await vi.importActual<any>('react-router-dom');
  return { ...actual, useNavigate: () => mockNavigate };
});

const { ServerReadyGate } = await import('../src/components/ServerReadyGate');

// The URL is given to the router, not to window.history: the gate reads the
// router's path, so that is where a test says which project the URL names.
const renderGate = (path = '/') => {
  return render(
    <MemoryRouter initialEntries={[path]}>
      <ServerReadyGate><div>app mounted</div></ServerReadyGate>
    </MemoryRouter>
  );
};

// Same value as READY_POLL_MS in ServerReadyGate.
const READY_POLL_MS = 1000;

beforeEach(() => {
  vi.clearAllMocks();
});

afterEach(() => {
  cleanup();
  vi.useRealTimers();
});

describe('ServerReadyGate', () => {
  it('shows the spinner while the server is warming', async () => {
    mockFetchInit.mockResolvedValue({ ready: false });

    renderGate();

    expect(await screen.findByText('Starting Hera…')).toBeTruthy();
    expect(screen.queryByText('app mounted')).toBeNull();
  });

  it('mounts the app once the server is ready', async () => {
    mockFetchInit.mockResolvedValue({ ready: true, project: { name: 'Alpha', documents: [] } });

    renderGate('/Alpha');

    expect(await screen.findByText('app mounted')).toBeTruthy();
    expect(mockNavigate).not.toHaveBeenCalled();
  });

  it('passes the URL project name, decoded', async () => {
    mockFetchInit.mockResolvedValue({ ready: true, project: { name: 'My Project', documents: [] } });

    renderGate('/My%20Project');

    await screen.findByText('app mounted');
    expect(mockFetchInit).toHaveBeenCalledWith('My Project');
  });

  it('corrects the URL when another project was loaded', async () => {
    mockFetchInit.mockResolvedValue({ ready: true, project: { name: 'Alpha', documents: [] } });

    renderGate('/NoSuchProject');

    await screen.findByText('app mounted');
    expect(mockNavigate).toHaveBeenCalledWith('/Alpha', { replace: true });
  });

  it('leaves an applet address alone when another project was loaded', async () => {
    mockFetchInit.mockResolvedValue({ ready: true, project: { name: 'Alpha', documents: [] } });

    renderGate('/NoSuchProject/applet/doc1');

    await screen.findByText('app mounted');
    expect(mockFetchInit).toHaveBeenCalledWith('NoSuchProject');
    expect(mockNavigate).not.toHaveBeenCalled();
  });

  it('keeps polling when the server does not answer', async () => {
    mockFetchInit.mockRejectedValueOnce(new Error('down'));
    mockFetchInit.mockResolvedValue({ ready: true, project: { name: 'Alpha', documents: [] } });

    // Fake timers so the test does not sit through the real poll wait.
    vi.useFakeTimers();
    renderGate();

    await act(async () => {
      await vi.advanceTimersByTimeAsync(READY_POLL_MS);
    });

    expect(screen.getByText('app mounted')).toBeTruthy();
    expect(mockFetchInit.mock.calls.length).toBeGreaterThan(1);
  });
});
