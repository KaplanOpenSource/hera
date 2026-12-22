import { describe, it, expect, vi, afterEach } from 'vitest';
import { render, screen, cleanup, fireEvent, act } from '@testing-library/react';
import { ExplorerTitle } from '../src/components/project/ExplorerTitle';

const mockPushError = vi.fn();
vi.mock('../src/io/snackbar', () => ({
  pushError: (...args: unknown[]) => mockPushError(...args),
}));

const setClipboard = (clipboard: unknown) => {
  Object.defineProperty(navigator, 'clipboard', { value: clipboard, configurable: true });
};

const textButton = () => {
  return screen.getByText('Explorer');
};

const copyButton = () => {
  return screen.getByLabelText('Copy project folder path');
};

const hover = async (element: HTMLElement) => {
  fireEvent.mouseOver(element);
  return await screen.findByRole('tooltip');
};

describe('ExplorerTitle', () => {
  afterEach(() => {
    cleanup();
    setClipboard(undefined);
    mockPushError.mockClear();
    vi.useRealTimers();
    vi.restoreAllMocks();
  });

  it('opens the config from the text, and its tooltip shows the folder', async () => {
    const onOpenConfig = vi.fn();
    render(<ExplorerTitle title="Explorer" path="/tmp/test" onOpenConfig={onOpenConfig} />);
    expect((await hover(textButton())).textContent).toBe('Open project configProject folder: /tmp/test');

    fireEvent.click(textButton());

    expect(onOpenConfig).toHaveBeenCalledOnce();
  });

  it('copies from the icon and says Copied! for 2 seconds', async () => {
    const writeText = vi.fn().mockResolvedValue(undefined);
    const onOpenConfig = vi.fn();
    setClipboard({ writeText });
    render(<ExplorerTitle title="Explorer" path="/tmp/test" onOpenConfig={onOpenConfig} />);
    expect((await hover(copyButton())).textContent).toBe('Project folder: /tmp/testClick to copy');

    vi.useFakeTimers();
    await act(async () => { fireEvent.click(copyButton()); });

    expect(writeText).toHaveBeenCalledWith('/tmp/test');
    expect(onOpenConfig).not.toHaveBeenCalled();
    expect(screen.getByRole('tooltip').textContent).toBe('Project folder: /tmp/testCopied!');
    act(() => { vi.advanceTimersByTime(2000); });
    expect(screen.getByRole('tooltip').textContent).toBe('Project folder: /tmp/testClick to copy');
  });

  it('reports an error when the browser has no clipboard', async () => {
    setClipboard(undefined);
    render(<ExplorerTitle title="Explorer" path="/tmp/test" onOpenConfig={() => {}} />);
    await hover(copyButton());

    await act(async () => { fireEvent.click(copyButton()); });

    expect(mockPushError).toHaveBeenCalledOnce();
    expect(screen.queryByText(/Copied!/)).toBeNull();
  });

  it('reports an error when the write is refused', async () => {
    const consoleError = vi.spyOn(console, 'error').mockImplementation(() => {});
    setClipboard({ writeText: vi.fn().mockRejectedValue(new Error('refused')) });
    render(<ExplorerTitle title="Explorer" path="/tmp/test" onOpenConfig={() => {}} />);
    await hover(copyButton());

    await act(async () => { fireEvent.click(copyButton()); });

    expect(consoleError).toHaveBeenCalledOnce();
    expect(mockPushError).toHaveBeenCalledOnce();
    expect(screen.queryByText(/Copied!/)).toBeNull();
  });

  it('has no copy icon without a folder', async () => {
    render(<ExplorerTitle title="Explorer" onOpenConfig={() => {}} />);

    expect((await hover(textButton())).textContent).toBe('Open project configNo project folder');
    expect(screen.queryByLabelText('Copy project folder path')).toBeNull();
  });
});
