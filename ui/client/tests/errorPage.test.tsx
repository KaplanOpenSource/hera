import { describe, it, expect, vi, beforeEach, afterEach } from 'vitest';
import { render, screen, cleanup, fireEvent } from '@testing-library/react';
import { MemoryRouter } from 'react-router-dom';
import App from '../src/App';
import { buildNumber } from '../src/buildNumber';
import { ErrorCatcher } from '../src/components/error/ErrorCatcher';
import { useServerUserStore } from '../src/stores/useServerUserStore';

// Stands in for any part of the app that crashes.
vi.mock('../src/components/ServerReadyGate', () => ({
  ServerReadyGate: () => {
    throw new Error('Gate broke');
  },
}));

const ADDRESS = 'http://test/P/doc1';
const reload = vi.fn();

// In development the browser prints the crash itself; in jsdom that goes through this console.
const browserConsole = (globalThis as any).jsdom.virtualConsole;
const browserErrors = vi.fn();
const browserPrinters = browserConsole.listeners('jsdomError');

const BrokenPart = ({
  thrown,
}: {
  thrown: unknown,
}) => {
  throw thrown;
};

const renderCrash = (thrown: unknown = new Error('Part broke')) => {
  return render(
    <ErrorCatcher>
      <BrokenPart thrown={thrown} />
    </ErrorCatcher>
  );
};

const setClipboard = (clipboard: unknown) => {
  Object.defineProperty(navigator, 'clipboard', { value: clipboard, configurable: true });
};

const clickButton = (name: string) => {
  fireEvent.click(screen.getByRole('button', { name }));
};

const detailsText = () => {
  return screen.getByTestId('error-details').textContent ?? '';
};

describe('error page', () => {
  let consoleError: ReturnType<typeof vi.spyOn>;

  beforeEach(() => {
    consoleError = vi.spyOn(console, 'error').mockImplementation(() => {});
    browserConsole.removeAllListeners('jsdomError');
    browserConsole.on('jsdomError', browserErrors);
    vi.stubGlobal('location', { href: ADDRESS, reload });
    useServerUserStore.setState({ heraVersion: '1.2.3' });
  });

  afterEach(() => {
    cleanup();
    consoleError.mockRestore();
    browserConsole.removeAllListeners('jsdomError');
    for (const printer of browserPrinters) {
      browserConsole.on('jsdomError', printer);
    }
    browserErrors.mockReset();
    vi.unstubAllGlobals();
    vi.useRealTimers();
    // jsdom has no clipboard of its own, so removing ours restores it.
    Reflect.deleteProperty(navigator, 'clipboard');
    reload.mockReset();
    useServerUserStore.setState({ heraVersion: null });
  });

  it('draws its children when nothing crashes', () => {
    render(<ErrorCatcher><div>All good</div></ErrorCatcher>);
    expect(screen.getByText('All good')).toBeDefined();
    expect(screen.queryByText('Hera hit an error')).toBeNull();
  });

  it('shows the message after a crash, and the error is in the console', () => {
    renderCrash();
    expect(screen.getByText('Hera hit an error')).toBeDefined();
    expect(browserErrors.mock.calls.flat().join('\n')).toContain('Part broke');
    // React's own log is the only one, so the crash is not logged twice.
    expect(consoleError).toHaveBeenCalledTimes(1);
    expect(consoleError.mock.calls[0][0]).toContain('The above error occurred in the <BrokenPart> component');
  });

  it('catches a crash inside App', () => {
    render(<MemoryRouter><App /></MemoryRouter>);
    expect(screen.getByText('Hera hit an error')).toBeDefined();
    clickButton('Show details');
    expect(detailsText()).toContain('Gate broke');
  });

  it('keeps the details closed until they are asked for', () => {
    renderCrash();
    expect(screen.queryByTestId('error-details')).toBeNull();
    clickButton('Show details');
    expect(detailsText()).toContain('Error: Part broke');
    expect(detailsText()).toContain(`Browser: ${navigator.userAgent}`);
    expect(detailsText()).toContain(`Address: ${ADDRESS}`);
    clickButton('Hide details');
    expect(screen.queryByTestId('error-details')).toBeNull();
  });

  it('shows the time of the crash, not of a later redraw', () => {
    vi.useFakeTimers();
    vi.setSystemTime(new Date('2026-01-02T03:04:05Z'));
    renderCrash();
    vi.setSystemTime(new Date('2026-01-02T09:00:00Z'));
    clickButton('Show details');
    expect(detailsText()).toContain('Time: 2026-01-02T03:04:05.000Z');
  });

  it('says the version is unknown before the server answered', () => {
    useServerUserStore.setState({ heraVersion: null });
    renderCrash();
    clickButton('Show details');
    expect(detailsText()).toContain(`Version: hera unknown | build ${buildNumber}`);
  });

  it.each([
    ['a text', 'just text', 'just text'],
    ['zero', 0, '0'],
  ])('shows a thrown value that is not an Error: %s', (_name, thrown, shown) => {
    renderCrash(thrown);
    expect(screen.getByText('Hera hit an error')).toBeDefined();
    clickButton('Show details');
    expect(detailsText().startsWith(`${shown}\n`)).toBe(true);
  });

  it('copies the error, the component list and the version', async () => {
    const writeText = vi.fn().mockResolvedValue(undefined);
    setClipboard({ writeText });
    renderCrash();
    clickButton('Copy');
    expect(await screen.findByRole('button', { name: 'Copied' })).toBeDefined();
    expect(writeText).toHaveBeenCalledTimes(1);
    const copied = writeText.mock.calls[0][0];
    expect(copied).toContain('Error: Part broke');
    expect(copied).toMatch(/Components:\n\s+at BrokenPart/);
    expect(copied).toContain(`Version: hera 1.2.3 | build ${buildNumber}`);
    expect(screen.queryByTestId('error-details')).toBeNull();
  });

  it('opens and selects the details when there is no clipboard', () => {
    setClipboard(undefined);
    renderCrash();
    clickButton('Copy');
    expect(window.getSelection()?.toString()).toBe(detailsText());
    expect(screen.getByText(/Press Ctrl\+C/)).toBeDefined();
    expect(screen.queryByRole('button', { name: 'Copied' })).toBeNull();
  });

  it('opens and selects the details when the clipboard refuses', async () => {
    const refusal = new Error('Not allowed');
    setClipboard({ writeText: vi.fn().mockRejectedValue(refusal) });
    renderCrash();
    clickButton('Copy');
    expect(await screen.findByText(/Press Ctrl\+C/)).toBeDefined();
    expect(window.getSelection()?.toString()).toBe(detailsText());
    expect(consoleError).toHaveBeenCalledWith(expect.any(String), refusal);
  });

  it('reloads the page', () => {
    renderCrash();
    clickButton('Reload');
    expect(reload).toHaveBeenCalledTimes(1);
  });
});
