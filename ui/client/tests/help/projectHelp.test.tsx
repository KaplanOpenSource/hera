import { act, cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import { MemoryRouter, useLocation } from 'react-router-dom';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { ProjectHelp } from '../../src/components/help/ProjectHelp';
import { useProjectListStore } from '../../src/stores/useProjectListStore';

const onNewChat = vi.fn();

const Path = () => {
  return <div data-testid="path">{useLocation().pathname}</div>;
};

beforeEach(() => {
  useProjectListStore.setState({ projectNames: [{ name: 'defaultProject' }, { name: 'P' }] });
});

afterEach(() => {
  cleanup();
});

const renderHelp = () => {
  render(
    <MemoryRouter initialEntries={['/P']}>
      <ProjectHelp onNewChat={onNewChat} onDocumentCreated={() => {}} />
      <Path />
    </MemoryRouter>
  );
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

  it('goes back to the project cards', () => {
    renderHelp();
    fireEvent.click(screen.getByRole('button', { name: /choose project/i }));
    expect(screen.getByTestId('path').textContent).toBe('/defaultProject');
  });

  it('has no way back without a defaultProject', () => {
    useProjectListStore.setState({ projectNames: [{ name: 'P' }] });
    renderHelp();
    expect(screen.queryByRole('button', { name: /choose project/i })).toBeNull();
  });

  it('orders the buttons: notebook, chat, choose project, documentation', () => {
    renderHelp();
    const names = screen.getAllByRole('button').map(b => b.textContent);
    expect(names).toEqual(['New notebook', 'New chat', 'Choose project', 'Documentation']);
  });
});
