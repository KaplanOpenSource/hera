import { describe, it, expect, afterEach, vi } from 'vitest';
import { render, screen, cleanup, fireEvent } from '@testing-library/react';
import { OpenAppletButton } from '../src/components/applet/OpenAppletButton';

const TOOLTIP = 'Open as applet in a new tab (shows the saved workflow)';

afterEach(() => {
  cleanup();
  vi.restoreAllMocks();
});

describe('OpenAppletButton', () => {
  it('opens the applet address in a new tab on click', () => {
    const open = vi.spyOn(window, 'open').mockImplementation(() => { return null; });
    render(<OpenAppletButton projectName="my project" docId="doc1" />);

    fireEvent.click(screen.getByRole('button'));

    expect(open).toHaveBeenCalledTimes(1);
    expect(open).toHaveBeenCalledWith('/my%20project/applet/doc1', '_blank');
  });

  it('has the tooltip text and is not disabled', () => {
    render(<OpenAppletButton projectName="P" docId="doc1" />);

    expect(screen.getByLabelText(TOOLTIP)).toBeTruthy();
    expect((screen.getByRole('button') as HTMLButtonElement).disabled).toBe(false);
  });
});
