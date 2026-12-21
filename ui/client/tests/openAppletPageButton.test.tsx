import { describe, it, expect, vi, afterEach } from 'vitest';
import { cleanup, fireEvent, render, screen } from '@testing-library/react';
import { OpenAppletPageButton } from '../src/components/applet/OpenAppletPageButton';

afterEach(() => {
  cleanup();
  vi.restoreAllMocks();
});

describe('OpenAppletPageButton', () => {
  it('opens the applet page of the name in a new tab', () => {
    const open = vi.spyOn(window, 'open').mockImplementation(() => { return null; });
    render(<OpenAppletPageButton projectName="P" appletKey="My applet" />);

    fireEvent.click(screen.getByRole('button', { name: 'Open the applet in a new tab' }));

    expect(open).toHaveBeenCalledWith('/P/applet/My%20applet', '_blank');
  });
});
