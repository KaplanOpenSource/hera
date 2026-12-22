import { act, cleanup, fireEvent, render, screen } from '@testing-library/react';
import { MemoryRouter, useLocation } from 'react-router-dom';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { WelcomeHelp } from '../../src/components/help/WelcomeHelp';
import { useProjectListStore } from '../../src/stores/useProjectListStore';
import { mockApiCall } from '../helpers/mockApiCall';

const Path = () => {
  return <div data-testid="path">{useLocation().pathname}</div>;
};

const FOLDERS = {
  projects: [
    { name: 'ALPHA', filesDirectory: '/data/projects/alpha', folderState: 'hasFiles', documentCount: 1 },
    { name: 'BETA', filesDirectory: '', folderState: 'noFolder', documentCount: 3 },
  ],
};

beforeEach(async () => {
  mockApiCall().getJson.mockResolvedValue(FOLDERS);
  useProjectListStore.setState({ projectNames: [{ name: 'defaultProject' }, { name: 'ALPHA' }, { name: 'BETA' }] });
  await act(async () => {
    render(
      <MemoryRouter>
        <WelcomeHelp />
        <Path />
      </MemoryRouter>
    );
  });
});

afterEach(() => {
  cleanup();
});

describe('WelcomeHelp', () => {
  it('lists the projects without defaultProject', () => {
    expect(screen.getByText('ALPHA')).toBeDefined();
    expect(screen.getByText('BETA')).toBeDefined();
    expect(screen.queryByText('defaultProject')).toBeNull();
  });

  it('goes to the clicked project', () => {
    fireEvent.click(screen.getByText('BETA'));
    expect(screen.getByTestId('path').textContent).toBe('/BETA');
  });

  it('shows the folder and the document count on each card', () => {
    const alpha = screen.getByText('ALPHA').closest('button')!;
    expect(alpha.textContent).toContain('/data/projects/alpha');
    expect(alpha.textContent).toContain('1 document');
    const beta = screen.getByText('BETA').closest('button')!;
    expect(beta.textContent).toContain('3 documents');
  });

  it('scrolls the cards without the title and buttons', () => {
    const scroll = screen.getByTestId('help-scroll');
    expect(scroll.contains(screen.getByText('ALPHA'))).toBe(true);
    expect(scroll.contains(screen.getByText('Welcome to Hera'))).toBe(false);
    expect(scroll.contains(screen.getByRole('button', { name: /add project/i }))).toBe(false);
  });
});
