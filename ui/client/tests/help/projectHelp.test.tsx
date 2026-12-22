import { act, cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { ProjectHelp } from '../../src/components/help/ProjectHelp';

const onNewChat = vi.fn();

afterEach(() => {
  cleanup();
});

const renderHelp = () => {
  render(<ProjectHelp onNewChat={onNewChat} onDocumentCreated={() => {}} />);
};

describe('ProjectHelp', () => {
  it('opens the Add Document window with Notebook picked', async () => {
    renderHelp();
    await act(async () => {
      fireEvent.click(screen.getByRole('button', { name: /new notebook/i }));
    });
    const dialog = await screen.findByRole('dialog');
    const picked = within(dialog).getByRole('button', { name: 'Notebook' });
    expect(picked.getAttribute('aria-pressed')).toBe('true');
    expect(within(dialog).getByDisplayValue('Notebook1')).toBeDefined();
  });

  it('asks for a new chat', () => {
    renderHelp();
    fireEvent.click(screen.getByRole('button', { name: /new chat/i }));
    expect(onNewChat).toHaveBeenCalledTimes(1);
  });
});
