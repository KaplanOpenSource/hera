import { cleanup, fireEvent, render, screen } from '@testing-library/react';
import { MemoryRouter, useLocation } from 'react-router-dom';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { WelcomeHelp } from '../../src/components/help/WelcomeHelp';
import { useProjectListStore } from '../../src/stores/useProjectListStore';

const Path = () => {
  return <div data-testid="path">{useLocation().pathname}</div>;
};

beforeEach(() => {
  useProjectListStore.setState({ projectNames: [{ name: 'defaultProject' }, { name: 'ALPHA' }, { name: 'BETA' }] });
  render(
    <MemoryRouter>
      <WelcomeHelp />
      <Path />
    </MemoryRouter>
  );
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
});
